// Raw DEFLATE (RFC 1951) decoder, written from the specification.
// Used to decode BGZF blocks of BAM files (no zlib headers are available).
// The input buffer must have at least kInflatePad readable zero bytes after
// its end.
#pragma once
#include <cstddef>
#include <cstdint>
#include <cstring>

namespace inflate_impl {

constexpr size_t kInflatePad = 32;

static const uint16_t kLenBase[29] = {3,  4,  5,  6,  7,  8,  9,  10, 11,  13,  15,  17,  19,  23, 27,
                                      31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
static const uint8_t kLenExtra[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2,
                                      2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
static const uint16_t kDistBase[30] = {1,    2,    3,    4,    5,    7,     9,     13,    17,  25,
                                       33,   49,   65,   97,   129,  193,   257,   385,   513, 769,
                                       1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577};
static const uint8_t kDistExtra[30] = {0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6,
                                       6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};

constexpr int kFastBits = 10;

struct Huffman {
  // fast[t] = (sym << 4) | len for codes of length <= kFastBits; 0 if longer.
  uint16_t fast[1 << kFastBits];
  uint16_t count[16];
  uint16_t symbol[320];

  // Returns false on an over-subscribed code.
  bool build(const uint8_t* lengths, int n) {
    memset(count, 0, sizeof(count));
    for (int i = 0; i < n; i++) count[lengths[i]]++;
    count[0] = 0;
    int left = 1;
    for (int len = 1; len < 16; len++) {
      left <<= 1;
      left -= count[len];
      if (left < 0) return false;
    }
    uint16_t offs[16];
    offs[1] = 0;
    for (int len = 1; len < 15; len++) offs[len + 1] = offs[len] + count[len];
    for (int i = 0; i < n; i++)
      if (lengths[i]) symbol[offs[lengths[i]]++] = (uint16_t)i;
    memset(fast, 0, sizeof(fast));
    int code = 0, idx = 0;
    for (int len = 1; len <= kFastBits; len++) {
      for (int k = 0; k < count[len]; k++) {
        int sym = symbol[idx++];
        int rev = 0;
        for (int b = 0; b < len; b++) rev |= ((code >> b) & 1) << (len - 1 - b);
        for (int t = rev; t < (1 << kFastBits); t += (1 << len)) fast[t] = (uint16_t)((sym << 4) | len);
        code++;
      }
      code <<= 1;
    }
    return true;
  }
};

struct BitReader {
  const uint8_t* p;
  const uint8_t* limit;  // end of input + 8 (padding guarantees 8 readable bytes up to here)
  uint64_t buf;
  int cnt;
  inline void refill() {
    uint64_t v;
    memcpy(&v, p, 8);
    buf |= v << cnt;
    p += (63 - cnt) >> 3;
    cnt |= 56;
  }
  inline uint32_t peek(int n) const { return (uint32_t)(buf & ((1ull << n) - 1)); }
  inline void consume(int n) {
    buf >>= n;
    cnt -= n;
  }
  inline uint32_t bits(int n) {
    uint32_t v = peek(n);
    consume(n);
    return v;
  }
};

static inline int decode_slow(BitReader& br, const Huffman& h) {
  int code = 0, first = 0, index = 0;
  uint64_t b = br.buf;
  for (int len = 1; len < 16; len++) {
    code |= (int)(b & 1);
    b >>= 1;
    int count = h.count[len];
    if (code - count < first) {
      br.consume(len);
      return h.symbol[index + (code - first)];
    }
    index += count;
    first += count;
    first <<= 1;
    code <<= 1;
  }
  return -1;
}

static inline int decode_sym(BitReader& br, const Huffman& h) {
  uint16_t e = h.fast[br.peek(kFastBits)];
  if (e) {
    br.consume(e & 15);
    return e >> 4;
  }
  return decode_slow(br, h);
}

struct FixedTables {
  Huffman lit, dist;
  FixedTables() {
    uint8_t lens[288];
    int i = 0;
    for (; i < 144; i++) lens[i] = 8;
    for (; i < 256; i++) lens[i] = 9;
    for (; i < 280; i++) lens[i] = 7;
    for (; i < 288; i++) lens[i] = 8;
    lit.build(lens, 288);
    uint8_t dl[30];
    for (int k = 0; k < 30; k++) dl[k] = 5;
    dist.build(dl, 30);
  }
};

static const FixedTables& fixed_tables() {
  static const FixedTables t;  // thread-safe initialization (C++11)
  return t;
}

// Decode a raw deflate stream. Returns bytes written, or -1 on error.
static long inflate_raw(const uint8_t* in, size_t in_len, uint8_t* out, size_t out_cap) {
  BitReader br;
  br.p = in;
  br.limit = in + in_len + 8;
  br.buf = 0;
  br.cnt = 0;
  uint8_t* o = out;
  uint8_t* oend = out + out_cap;
  Huffman lit, dist;
  int last = 0;
  while (!last) {
    if (br.p > br.limit) return -1;
    br.refill();
    last = br.bits(1);
    int type = br.bits(2);
    if (type == 0) {
      br.consume(br.cnt & 7);
      br.refill();
      uint32_t len = br.bits(16);
      uint32_t nlen = br.bits(16);
      if ((len ^ 0xffff) != nlen) return -1;
      while (len > 0 && br.cnt >= 8) {
        if (o >= oend) return -1;
        *o++ = (uint8_t)br.bits(8);
        len--;
      }
      if (len > 0) {
        // buffer drained (cnt == 0); br.p is the next unread byte
        if ((size_t)(in + in_len - br.p) < len || (size_t)(oend - o) < len) return -1;
        memcpy(o, br.p, len);
        o += len;
        br.p += len;
        br.buf = 0;
        br.cnt = 0;
      }
      continue;
    }
    const Huffman* L;
    const Huffman* D;
    if (type == 1) {
      L = &fixed_tables().lit;
      D = &fixed_tables().dist;
    } else if (type == 2) {
      br.refill();
      int hlit = br.bits(5) + 257;
      int hdist = br.bits(5) + 1;
      int hclen = br.bits(4) + 4;
      if (hlit > 286 || hdist > 30) return -1;
      static const uint8_t order[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
      uint8_t cl[19];
      memset(cl, 0, sizeof(cl));
      for (int i = 0; i < hclen; i++) {
        br.refill();
        cl[order[i]] = (uint8_t)br.bits(3);
      }
      Huffman clh;
      if (!clh.build(cl, 19)) return -1;
      uint8_t lens[320];
      int n = 0;
      while (n < hlit + hdist) {
        if (br.p > br.limit) return -1;
        br.refill();
        int sym = decode_sym(br, clh);
        if (sym < 0) return -1;
        if (sym < 16) {
          lens[n++] = (uint8_t)sym;
        } else {
          int rep, val = 0;
          if (sym == 16) {
            if (n == 0) return -1;
            val = lens[n - 1];
            rep = 3 + br.bits(2);
          } else if (sym == 17) {
            rep = 3 + br.bits(3);
          } else {
            rep = 11 + br.bits(7);
          }
          if (n + rep > hlit + hdist) return -1;
          while (rep--) lens[n++] = (uint8_t)val;
        }
      }
      if (!lit.build(lens, hlit)) return -1;
      if (!dist.build(lens + hlit, hdist)) return -1;
      L = &lit;
      D = &dist;
    } else {
      return -1;
    }
    for (;;) {
      if (br.p > br.limit) return -1;
      br.refill();
      int sym = decode_sym(br, *L);
      if (sym < 256) {
        if (sym < 0 || o >= oend) return -1;
        *o++ = (uint8_t)sym;
        continue;
      }
      if (sym == 256) break;
      sym -= 257;
      if (sym >= 29) return -1;
      int len = kLenBase[sym] + (int)br.bits(kLenExtra[sym]);
      int ds = decode_sym(br, *D);
      if (ds < 0 || ds >= 30) return -1;
      br.refill();
      int d = kDistBase[ds] + (int)br.bits(kDistExtra[ds]);
      if (d > o - out || oend - o < len) return -1;
      const uint8_t* src = o - d;
      if (d >= 8 && oend - o >= len + 8) {
        uint8_t* dst = o;
        int l = len;
        while (l > 0) {
          uint64_t v;
          memcpy(&v, src, 8);
          memcpy(dst, &v, 8);
          src += 8;
          dst += 8;
          l -= 8;
        }
      } else {
        for (int i = 0; i < len; i++) o[i] = src[i];
      }
      o += len;
    }
  }
  return (long)(o - out);
}

}  // namespace inflate_impl
