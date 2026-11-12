// Minimal BGZF / BAM / BAI reader (written from the SAM/BAM specification).
#pragma once
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

#include "inflate.h"

class BgzfReader {
 public:
  ~BgzfReader() {
    if (fd_ >= 0) close(fd_);
  }
  bool open(const std::string& path) {
    fd_ = ::open(path.c_str(), O_RDONLY);
    if (fd_ < 0) return false;
    struct stat st;
    if (fstat(fd_, &st) != 0) return false;
    file_size_ = (uint64_t)st.st_size;
    cbuf_.resize(kCBufSize + inflate_impl::kInflatePad);
    ubuf_.resize(65536 + 64);
    return true;
  }
  uint64_t file_size() const { return file_size_; }

  // Position at a virtual file offset.
  bool seek(uint64_t voff) {
    uint64_t coff = voff >> 16;
    uint32_t uoff = (uint32_t)(voff & 0xffff);
    eof_ = false;
    if (!read_block_at(coff)) return false;
    if (uoff > ulen_) return false;
    upos_ = uoff;
    return true;
  }
  uint64_t tell() const { return (cur_block_ << 16) | upos_; }

  // Read exactly n bytes; returns false at EOF / error.
  bool read(void* dst, size_t n) {
    uint8_t* d = (uint8_t*)dst;
    while (n > 0) {
      if (upos_ >= ulen_) {
        if (eof_) return false;
        if (!read_block_at(next_block_)) return false;
        if (eof_) return false;
        continue;
      }
      size_t k = ulen_ - upos_;
      if (k > n) k = n;
      memcpy(d, ubuf_.data() + upos_, k);
      upos_ += k;
      d += k;
      n -= k;
    }
    return true;
  }
  bool error() const { return error_; }

 private:
  static constexpr size_t kCBufSize = 4u << 20;
  int fd_ = -1;
  uint64_t file_size_ = 0;
  std::vector<uint8_t> cbuf_;
  uint64_t cbuf_off_ = 0;
  size_t cbuf_len_ = 0;
  std::vector<uint8_t> ubuf_;
  size_t ulen_ = 0, upos_ = 0;
  uint64_t cur_block_ = 0, next_block_ = 0;
  bool eof_ = false;
  bool error_ = false;

  // Make [off, off+need) available in cbuf_; returns pointer or null.
  const uint8_t* fetch(uint64_t off, size_t need) {
    if (off >= cbuf_off_ && off + need <= cbuf_off_ + cbuf_len_) return cbuf_.data() + (off - cbuf_off_);
    if (need > kCBufSize) return nullptr;
    if (off >= file_size_) return nullptr;
    size_t want = kCBufSize;
    if (off + want > file_size_) want = (size_t)(file_size_ - off);
    if (want < need) return nullptr;
    size_t got = 0;
    while (got < want) {
      ssize_t r = pread(fd_, cbuf_.data() + got, want - got, (off_t)(off + got));
      if (r <= 0) break;
      got += (size_t)r;
    }
    if (got < need) return nullptr;
    cbuf_off_ = off;
    cbuf_len_ = got;
    memset(cbuf_.data() + got, 0, inflate_impl::kInflatePad);
    return cbuf_.data();
  }

  bool read_block_at(uint64_t coff) {
    cur_block_ = coff;
    ulen_ = upos_ = 0;
    if (coff >= file_size_) {
      eof_ = true;
      next_block_ = coff;
      return true;
    }
    const uint8_t* h = fetch(coff, 18);
    if (!h) {
      eof_ = true;
      return true;
    }
    if (h[0] != 31 || h[1] != 139 || h[2] != 8 || !(h[3] & 4)) {
      error_ = true;
      return false;
    }
    uint16_t xlen = (uint16_t)(h[10] | (h[11] << 8));
    h = fetch(coff, 12 + (size_t)xlen);
    if (!h) {
      error_ = true;
      return false;
    }
    int bsize = -1;
    size_t p = 12;
    while (p + 4 <= 12 + (size_t)xlen) {
      uint8_t si1 = h[p], si2 = h[p + 1];
      uint16_t slen = (uint16_t)(h[p + 2] | (h[p + 3] << 8));
      if (si1 == 66 && si2 == 67 && slen == 2) bsize = h[p + 4] | (h[p + 5] << 8);
      p += 4 + slen;
    }
    if (bsize < 0) {
      error_ = true;
      return false;
    }
    size_t total = (size_t)bsize + 1;
    h = fetch(coff, total);
    if (!h) {
      error_ = true;
      return false;
    }
    // the padding after cbuf_ data is zero only at the end of the buffer; copy if needed
    size_t cdata_off = 12 + (size_t)xlen;
    size_t clen = total - cdata_off - 8;
    uint32_t isize = (uint32_t)h[total - 4] | ((uint32_t)h[total - 3] << 8) | ((uint32_t)h[total - 2] << 16) |
                     ((uint32_t)h[total - 1] << 24);
    next_block_ = coff + total;
    if (isize == 0) {
      ulen_ = 0;
      return true;
    }
    if (isize > 65536) {
      error_ = true;
      return false;
    }
    // inflate needs kInflatePad readable bytes after the input: the 8-byte
    // trailer plus following data/padding in cbuf_ satisfy this unless the
    // block is at the very end of the buffer, in which case fetch() padded it.
    const uint8_t* cdata = h + cdata_off;
    size_t avail_after = (cbuf_.data() + cbuf_len_ + inflate_impl::kInflatePad) - (cdata + clen);
    std::vector<uint8_t> tmp;
    if (avail_after < inflate_impl::kInflatePad) {
      tmp.assign(cdata, cdata + clen);
      tmp.resize(clen + inflate_impl::kInflatePad, 0);
      cdata = tmp.data();
    }
    long n = inflate_impl::inflate_raw(cdata, clen, ubuf_.data(), 65536);
    if (n < 0 || (uint32_t)n != isize) {
      error_ = true;
      return false;
    }
    ulen_ = (size_t)n;
    return true;
  }
};

struct BamHeader {
  std::string text;
  std::vector<std::string> names;
  std::vector<int32_t> lens;
  uint64_t data_voff = 0;
  std::string platform;  // ILLUMINA / PACBIO / ONT (upper case)
};

static bool read_bam_header(BgzfReader& r, BamHeader& h) {
  if (!r.seek(0)) return false;
  char magic[4];
  if (!r.read(magic, 4) || memcmp(magic, "BAM\1", 4) != 0) return false;
  int32_t l_text;
  if (!r.read(&l_text, 4) || l_text < 0) return false;
  h.text.resize((size_t)l_text);
  if (l_text > 0 && !r.read(&h.text[0], (size_t)l_text)) return false;
  int32_t n_ref;
  if (!r.read(&n_ref, 4) || n_ref < 0) return false;
  for (int i = 0; i < n_ref; i++) {
    int32_t ln;
    if (!r.read(&ln, 4) || ln <= 0) return false;
    std::string nm((size_t)ln, '\0');
    if (!r.read(&nm[0], (size_t)ln)) return false;
    if (!nm.empty() && nm.back() == '\0') nm.pop_back();
    int32_t lr;
    if (!r.read(&lr, 4)) return false;
    h.names.push_back(nm);
    h.lens.push_back(lr);
  }
  h.data_voff = r.tell();
  // platform from the first @RG line carrying PL
  h.platform = "";
  size_t p = 0;
  while (p < h.text.size()) {
    size_t e = h.text.find('\n', p);
    if (e == std::string::npos) e = h.text.size();
    std::string line = h.text.substr(p, e - p);
    p = e + 1;
    if (line.compare(0, 3, "@RG") != 0) continue;
    size_t q = 0;
    bool found = false;
    while (q < line.size()) {
      size_t t = line.find('\t', q);
      if (t == std::string::npos) t = line.size();
      std::string f = line.substr(q, t - q);
      q = t + 1;
      if (f.compare(0, 3, "PL:") == 0) {
        std::string v = f.substr(3);
        for (auto& c : v) c = (char)toupper((unsigned char)c);
        while (!v.empty() && (v.back() == '\r' || v.back() == ' ')) v.pop_back();
        h.platform = v;
        found = true;
        break;
      }
    }
    if (found) break;
  }
  return true;
}

// Linear index (16 kb windows) of one reference from a BAI file.
static bool read_bai_linear(const std::string& path, int refid, std::vector<uint64_t>& lin) {
  FILE* f = fopen(path.c_str(), "rb");
  if (!f) return false;
  std::vector<uint8_t> d;
  {
    uint8_t buf[1 << 16];
    size_t n;
    while ((n = fread(buf, 1, sizeof(buf), f)) > 0) d.insert(d.end(), buf, buf + n);
    fclose(f);
  }
  auto rd32 = [&](size_t p) -> int32_t {
    int32_t v;
    memcpy(&v, &d[p], 4);
    return v;
  };
  auto rd64 = [&](size_t p) -> uint64_t {
    uint64_t v;
    memcpy(&v, &d[p], 8);
    return v;
  };
  if (d.size() < 8 || memcmp(d.data(), "BAI\1", 4) != 0) return false;
  int32_t n_ref = rd32(4);
  size_t p = 8;
  for (int r = 0; r < n_ref; r++) {
    if (p + 4 > d.size()) return false;
    int32_t n_bin = rd32(p);
    p += 4;
    for (int b = 0; b < n_bin; b++) {
      if (p + 8 > d.size()) return false;
      int32_t n_chunk = rd32(p + 4);
      p += 8 + 16 * (size_t)n_chunk;
    }
    if (p + 4 > d.size()) return false;
    int32_t n_intv = rd32(p);
    p += 4;
    if (p + 8 * (size_t)n_intv > d.size()) return false;
    if (r == refid) {
      lin.resize((size_t)n_intv);
      for (int i = 0; i < n_intv; i++) lin[i] = rd64(p + 8 * (size_t)i);
      return true;
    }
    p += 8 * (size_t)n_intv;
  }
  return false;
}
