// Germline small-variant caller: pileup candidates + haplotype realignment
// (pair-HMM) + diploid genotyping. See NOTES.md.
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

#include "bam.h"
#include "common.h"
#include "pairhmm.h"

// ------------------------------------------------------------------ params
struct Params {
  Platform platform = PL_ILLUMINA;
  int threads = 8;
  int min_mapq = 1;
  int mq0_as = 3;  // effective MAPQ given to MAPQ-0 reads when they are kept (min_mapq = 0)
  int min_bq = 10;          // bases below this are not counted as candidate support
  int geno_min_bq = 13;     // bases below this are ignored when genotyping SNVs from the pileup
  double err_floor = 0.01;  // P(ref base | hom-alt) floor (mismapped reads, contamination)
  double err_floor_ref = 0.0;  // P(alt base | hom-ref) floor (systematic errors; long reads)
  bool phasing = false;     // read-backed phasing (long reads)
  double marker_min_gq = 20;
  double read_cap = 4.0;    // max log10 evidence one read can give against a haplotype (3 for long reads)
  double complex_boost = 1.0;
  double hom_cap = 99.0;  // per-read evidence cap against homozygous genotypes (haplotype path)  // prior multiplier for an allele within 10 bp of another on the same haplotype
  double max_sor = 99.0;    // strand odds ratio filter
  double sb_sor = 2.5, sb_bqa = 34.0;
  double lr_max_sor = 4.5;  // long reads: strand-bias filter for het SNVs
  bool polyg_filter = false;
  int geno_edge_mask = 20;     // ignore bases this close to a clipped read end when genotyping SNVs
  int geno_edge_min_clip = 5;  // ... for soft clips at least this long  // strand-bias + low alt base quality filter (Illumina)
  double art_mq_diff = 15;  // mapping-artifact filter: ref-vs-alt read MAPQ difference
  double art_pp_diff = 0.3; // ... proper-pair fraction difference
  double art_nm_diff = 2.0; // ... mismatch burden (per 100 bp) difference
  double para_nm_diff = 2.5, para_max_af = 0.35;  // single-feature paralog rule
  int min_alt_count = 2;
  int edge_mask = 0;        // bases next to a clipped read end not used for candidates
  bool clip_candidates = true;  // derive indel candidates from soft clips (Illumina)
  int min_clip = 15;
  int max_cigar_indel = 100000;  // testing only
  double snv_min_af = 0.10;
  double indel_min_af = 0.06;
  int max_indel_len = 150;  // longer events are structural variants: not genotyped
  bool use_supplementary = false;
  int chunk_size = 1000000;
  int margin = 1000;
  int flank = 25;           // HMM window flank around a cluster
  int hap_ext = 12;         // extra haplotype bases on each side of the window
  int snv_join = 15;        // SNVs within this distance of an indel cluster join it
  double het_snv = 1e-3;
  bool titv_prior = false;
  double cpg_mult = 3.0;
  double het_indel = 1.25e-4;
  bool repeat_prior = true;      // indel prior from the repeat context
  double repeat_prior_frac = 0.3;  // per-allele het share of the locus polymorphism rate
  double gop = 1e-4;        // base gap-open probability (per hap position)
  double gcp = 0.1;
  double min_qual = 20.0;     // QUAL threshold at depth >= depth_hi
  double min_qual_lo = 5.0;   // QUAL threshold at depth <= depth_lo
  double depth_lo = 12.0, depth_hi = 28.0;
  bool local_qual = false;
  double ins_ext = 0.1;
  double str_gcp = 0.5;
  double hp_del_frac = 0.5;  // share of homopolymer indel errors that are deletions (long reads)
  int max_haps = 16;
  int max_reads_cluster = 200;
  int max_starts_per_kb = 1650;  // depth guard (see load_reads); 250 for long reads
  int max_cluster_span = 300;
  double max_cluster_cells = 3e7;  // pair-HMM work budget per cluster
  int hmm_max_bq = 40;
  bool calibrate = true;  // self-calibrate repeat indel error rates from the data
  bool calibrate_illumina_str = false;  // Illumina: use calibrated rates for STRs (period >= 2)
  bool fuzzy_indels = false;  // merge similar indel observations (long reads)
  int max_hp_indel = 0;       // >0: filter homopolymer-length indels in runs this long (ONT)
  bool verbose = false;
  int32_t debug_pos = -1;
};

static double now_s() {
  using namespace std::chrono;
  return duration_cast<duration<double>>(steady_clock::now().time_since_epoch()).count();
}

// ------------------------------------------------------------------ reference
static bool load_reference(const std::string& path, const std::string& want, std::string& seq,
                           std::string& got_name) {
  FILE* f = fopen(path.c_str(), "rb");
  if (!f) return false;
  std::vector<char> buf(1 << 20);
  std::string cur;
  bool in = false, done = false;
  std::string line;
  seq.clear();
  bool first_record = true;
  std::string first_name;
  std::string first_seq;
  // read whole file
  std::string data;
  size_t n;
  while ((n = fread(buf.data(), 1, buf.size(), f)) > 0) data.append(buf.data(), n);
  fclose(f);
  size_t p = 0;
  std::string name;
  std::string s;
  auto flush = [&]() {
    if (name.empty()) return;
    if (first_record) {
      first_name = name;
      first_seq = s;
      first_record = false;
    }
    if (name == want || (want == "chr20" && name == "20")) {
      seq = s;
      got_name = name;
      done = true;
    }
  };
  while (p < data.size() && !done) {
    size_t e = data.find('\n', p);
    if (e == std::string::npos) e = data.size();
    if (data[p] == '>') {
      flush();
      if (done) break;
      size_t sp = p + 1;
      size_t ne = sp;
      while (ne < e && !isspace((unsigned char)data[ne])) ne++;
      name = data.substr(sp, ne - sp);
      s.clear();
    } else {
      for (size_t k = p; k < e; k++) {
        char c = data[k];
        if (c == '\r' || c == ' ') continue;
        s.push_back((char)toupper((unsigned char)c));
      }
    }
    p = e + 1;
  }
  if (!done) flush();
  if (!done) {
    if (first_record) return false;
    seq = first_seq;
    got_name = first_name;
  }
  (void)in;
  (void)cur;
  (void)line;
  return true;
}

static inline uint8_t base_code(char c) {
  switch (c) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    default: return 4;
  }
}

// ------------------------------------------------------------------ globals
struct Global {
  Params P;
  std::string bam_path;
  std::string ref_seq;   // uppercase
  std::vector<uint8_t> ref_code;
  int32_t ref_len = 0;
  int refid = -1;
  BamHeader hdr;
  std::vector<uint64_t> lin;  // linear index
  std::vector<uint8_t> hp_len;  // homopolymer run length at each ref position (capped 255)
  double subsample = 1.0;       // development only: keep this fraction of read names
  // self-calibrated repeat indel error rates (log10 per read), by period 1..4 and units
  bool calib_ok = false;
  bool calib_has[5][31] = {};
  double calib_l10[5][31] = {};
  double calib_delfrac = -1.0;  // deletion share of homopolymer errors (runs >= 6)
};
static Global G;

// ------------------------------------------------------------------ read loading
static const uint8_t kSeqNt16[16] = {4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4};

static uint64_t hash_name(const char* s, int n) {
  uint64_t h = 1469598103934665603ull;
  for (int i = 0; i < n; i++) {
    h ^= (uint8_t)s[i];
    h *= 1099511628211ull;
  }
  return h;
}

struct LoadStats {
  uint64_t n_records = 0, n_kept = 0;
};

static uint64_t start_voffset(int32_t W0) {
  const auto& lin = G.lin;
  if (lin.empty()) return G.hdr.data_voff;
  int w = W0 >> 14;
  if (w >= (int)lin.size()) w = (int)lin.size() - 1;
  while (w >= 0 && lin[w] == 0) w--;
  if (w < 0) return G.hdr.data_voff;
  uint64_t v = lin[w];
  if (v < G.hdr.data_voff) v = G.hdr.data_voff;
  return v;
}

static bool load_reads(BgzfReader& bg, int32_t W0, int32_t W1, ReadSet& rs, LoadStats& st) {
  const Params& P = G.P;
  rs.clear();
  if (!bg.seek(start_voffset(W0))) return false;
  std::vector<uint8_t> rec;
  std::vector<uint32_t> cig;
  int32_t cap_bin = -1;
  int64_t cap_n = 0;
  for (;;) {
    int32_t bs;
    if (!bg.read(&bs, 4)) break;
    if (bs < 32) return false;
    rec.resize((size_t)bs);
    if (!bg.read(rec.data(), (size_t)bs)) return false;
    st.n_records++;
    int32_t refid, pos, l_seq;
    uint8_t l_rn, mapq;
    uint16_t n_cig, flag;
    memcpy(&refid, &rec[0], 4);
    memcpy(&pos, &rec[4], 4);
    l_rn = rec[8];
    mapq = rec[9];
    memcpy(&n_cig, &rec[12], 2);
    memcpy(&flag, &rec[14], 2);
    memcpy(&l_seq, &rec[16], 4);
    if (refid != G.refid) {
      if (refid < 0 || refid > G.refid) break;
      continue;
    }
    if (pos >= W1) break;
    if (flag & (0x4 | 0x100 | 0x200 | 0x400)) continue;
    if ((flag & 0x800) && !P.use_supplementary) continue;
    if (mapq < P.min_mapq) continue;
    if (mapq == 0) mapq = (uint8_t)P.mq0_as;  // only reached when min_mapq == 0
    if (l_seq <= 0) continue;
    size_t off = 32 + l_rn;
    size_t cig_off = off;
    size_t seq_off = cig_off + 4 * (size_t)n_cig;
    size_t qual_off = seq_off + (size_t)(l_seq + 1) / 2;
    size_t tag_off = qual_off + (size_t)l_seq;
    if (tag_off > rec.size()) return false;
    cig.resize(n_cig);
    if (n_cig) memcpy(cig.data(), &rec[cig_off], 4 * (size_t)n_cig);
    // long CIGAR stored in CG tag
    if (n_cig == 2 && (cig[0] & 0xf) == C_S && (int32_t)(cig[0] >> 4) == l_seq && (cig[1] & 0xf) == C_N) {
      size_t t = tag_off;
      while (t + 3 <= rec.size()) {
        char t0 = (char)rec[t], t1 = (char)rec[t + 1], ty = (char)rec[t + 2];
        t += 3;
        size_t sz = 0;
        if (ty == 'A' || ty == 'c' || ty == 'C') sz = 1;
        else if (ty == 's' || ty == 'S') sz = 2;
        else if (ty == 'i' || ty == 'I' || ty == 'f') sz = 4;
        else if (ty == 'Z' || ty == 'H') {
          while (t < rec.size() && rec[t] != 0) t++;
          t++;
          continue;
        } else if (ty == 'B') {
          char sub = (char)rec[t];
          int32_t cnt;
          memcpy(&cnt, &rec[t + 1], 4);
          size_t es = (sub == 'c' || sub == 'C') ? 1 : (sub == 's' || sub == 'S') ? 2 : 4;
          if (t0 == 'C' && t1 == 'G' && (sub == 'I' || sub == 'i')) {
            cig.resize((size_t)cnt);
            memcpy(cig.data(), &rec[t + 5], 4 * (size_t)cnt);
          }
          t += 5 + es * (size_t)cnt;
          continue;
        } else {
          break;
        }
        t += sz;
      }
    }
    int32_t end = pos;
    int32_t qlen = 0;
    for (uint32_t c : cig) {
      int op = c & 0xf;
      int32_t l = (int32_t)(c >> 4);
      if (op_ref(op)) end += l;
      if (op_query(op)) qlen += l;
    }
    if (qlen != l_seq) continue;  // malformed
    if (end <= W0) continue;
    if (end == pos) continue;
    Read r;
    r.pos = pos;
    r.end = end;
    r.flag = flag;
    r.mapq = mapq;
    r.len = l_seq;
    r.cig_off = (uint32_t)rs.cigar.size();
    r.n_cig = (uint32_t)cig.size();
    r.seq_off = rs.seq.size();
    r.name_hash = hash_name((const char*)&rec[32], l_rn > 0 ? l_rn - 1 : 0);
    // depth guard: cap the number of read starts per 1 kb bin (only extreme
    // pileups such as satellites hit it: ~250x of 151 bp reads; long reads
    // normally start 1-30 times per kb)
    {
      int32_t bin = pos >> 10;
      if (bin != cap_bin) {
        cap_bin = bin;
        cap_n = 0;
      }
      if (++cap_n > P.max_starts_per_kb) continue;
    }
    if (G.subsample < 1.0) {
      uint64_t h = r.name_hash + 0x9E3779B97F4A7C15ull;  // splitmix64 finalizer
      h = (h ^ (h >> 30)) * 0xBF58476D1CE4E5B9ull;
      h = (h ^ (h >> 27)) * 0x94D049BB133111EBull;
      h ^= h >> 31;
      if ((double)(h >> 11) / 9007199254740992.0 >= G.subsample) continue;
    }
    rs.cigar.insert(rs.cigar.end(), cig.begin(), cig.end());
    size_t so = rs.seq.size();
    rs.seq.resize(so + (size_t)l_seq);
    rs.qual.resize(so + (size_t)l_seq);
    const uint8_t* sp = &rec[seq_off];
    for (int32_t i = 0; i < l_seq; i++) {
      uint8_t v = (i & 1) ? (sp[i >> 1] & 0xf) : (sp[i >> 1] >> 4);
      rs.seq[so + i] = kSeqNt16[v];
    }
    const uint8_t* qp = &rec[qual_off];
    bool degenerate = qp[0] == 0xff;
    if (!degenerate) {
      // all-zero / near-zero qualities carry no information: treat as missing
      uint64_t qs = 0;
      for (int32_t i = 0; i < l_seq; i++) qs += qp[i];
      if (qs < 3ull * (uint64_t)l_seq) degenerate = true;
    }
    if (degenerate) {
      uint8_t dq = P.platform == PL_HIFI ? 30 : (P.platform == PL_ONT ? 15 : 20);
      for (int32_t i = 0; i < l_seq; i++) rs.qual[so + i] = dq;
    } else {
      for (int32_t i = 0; i < l_seq; i++) rs.qual[so + i] = qp[i] > 93 ? 93 : qp[i];
    }
    {
      // mismatch burden: high-quality mismatches + indel operations
      int nm = 0;
      int32_t rp = pos, qp = 0;
      for (uint32_t c : cig) {
        int op = c & 0xf;
        int32_t l = (int32_t)(c >> 4);
        if (op == C_M || op == C_EQ || op == C_X) {
          for (int32_t k = 0; k < l; k++) {
            int32_t gp = rp + k;
            if (gp >= 0 && gp < G.ref_len) {
              uint8_t b = rs.seq[so + qp + k];
              if (b < 4 && b != G.ref_code[gp] && rs.qual[so + qp + k] >= 20) nm++;
            }
          }
          rp += l;
          qp += l;
        } else if (op == C_I) {
          nm++;
          qp += l;
        } else if (op == C_D) {
          nm++;
          rp += l;
        } else if (op == C_N) {
          rp += l;
        } else if (op == C_S) {
          qp += l;
        }
      }
      r.nmm = (uint16_t)std::min(nm, 65535);
    }
    rs.reads.push_back(r);
    st.n_kept++;
  }
  return true;
}

// ------------------------------------------------------------------ candidates
struct IndelAgg {
  int count = 0;
  int fwd = 0;
  int qsum = 0;
};

struct Candidate {
  Allele a;
  int count = 0;
  int depth = 0;
  int32_t span_s = 0, span_e = 0;  // region of ambiguity (repeat-extended)
};

// left-normalize an indel against the reference
static void left_normalize(Allele& a) {
  const std::string& ref = G.ref_seq;
  if (a.rlen > 0 && a.alt.empty()) {
    // deletion of ref[pos, pos+rlen)
    while (a.pos > 0 && ref[a.pos - 1] == ref[a.pos + a.rlen - 1]) a.pos--;
  } else if (a.rlen == 0 && !a.alt.empty()) {
    while (a.pos > 0 && ref[a.pos - 1] == a.alt.back()) {
      char c = a.alt.back();
      a.alt.pop_back();
      a.alt.insert(a.alt.begin(), c);
      a.pos--;
    }
  }
}

// right-most equivalent position of a left-normalized indel
static int32_t right_shift_end(const Allele& a) {
  const std::string& ref = G.ref_seq;
  int32_t L = G.ref_len;
  if (a.rlen > 0 && a.alt.empty()) {
    int32_t p = a.pos;
    while (p + a.rlen < L && ref[p] == ref[p + a.rlen]) p++;
    return p + a.rlen;
  } else if (a.rlen == 0) {
    int32_t p = a.pos;
    std::string s = a.alt;
    while (p < L && ref[p] == s[0]) {
      char c = s[0];
      s.erase(s.begin());
      s.push_back(c);
      p++;
    }
    return p;
  }
  return a.rend();
}

static std::string indel_key(const Allele& a) {
  std::string k = std::to_string(a.pos) + ":" + std::to_string(a.rlen) + ":" + a.alt;
  return k;
}

// ------------------------------------------------------------------ per-read CIGAR walking
// Base of read r aligned to reference position p: returns read index or -1 (deleted / not covered)
static int read_index_at(const ReadSet& rs, const Read& r, int32_t p) {
  if (p < r.pos || p >= r.end) return -1;
  int32_t rp = r.pos, qp = 0;
  const uint32_t* c = &rs.cigar[r.cig_off];
  for (uint32_t k = 0; k < r.n_cig; k++) {
    int op = c[k] & 0xf;
    int32_t l = (int32_t)(c[k] >> 4);
    if (op == C_M || op == C_EQ || op == C_X) {
      if (p < rp + l) return qp + (p - rp);
      rp += l;
      qp += l;
    } else if (op == C_I || op == C_S) {
      qp += l;
    } else if (op == C_D || op == C_N) {
      if (p < rp + l) return -1;
      rp += l;
    }
  }
  return -1;
}

// Segment of read r overlapping ref window [ws, we): read coords [qs, qe).
static bool read_segment(const ReadSet& rs, const Read& r, int32_t ws, int32_t we, int& qs, int& qe,
                         bool include_clips) {
  qs = -1;
  qe = -1;
  int32_t rp = r.pos, qp = 0;
  const uint32_t* c = &rs.cigar[r.cig_off];
  for (uint32_t k = 0; k < r.n_cig; k++) {
    int op = c[k] & 0xf;
    int32_t l = (int32_t)(c[k] >> 4);
    if (op == C_M || op == C_EQ || op == C_X) {
      int32_t s = std::max(rp, ws), e = std::min(rp + l, we);
      if (s < e) {
        if (qs < 0) qs = qp + (s - rp);
        qe = qp + (e - rp);
      }
      rp += l;
      qp += l;
    } else if (op == C_I) {
      if (rp > ws && rp < we) {
        if (qs < 0) qs = qp;
        qe = qp + l;
      }
      qp += l;
    } else if (op == C_S) {
      if (include_clips) {
        if (k == 0 || (k == 1 && (c[0] & 0xf) == C_H)) {
          // leading clip: bases map to [rp - l, rp)
          int32_t s = std::max(rp - l, ws), e = std::min(rp, we);
          if (s < e) {
            int a = qp + (s - (rp - l));
            if (qs < 0 || a < qs) qs = a;
            if (qe < 0) qe = qp + (e - (rp - l));
          }
        } else {
          int32_t s = std::max(rp, ws), e = std::min(rp + l, we);
          if (s < e) {
            if (qs < 0) qs = qp + (s - rp);
            qe = qp + (e - rp);
          }
        }
      }
      qp += l;
    } else if (op == C_D || op == C_N) {
      rp += l;
    }
  }
  return qs >= 0 && qe > qs;
}

// Indel / SNV events of a read within [ws, we) (normalized), for haplotype support patterns.
static void read_events(const ReadSet& rs, const Read& r, int32_t ws, int32_t we, std::vector<Allele>& ev,
                        int min_bq) {
  ev.clear();
  int32_t rp = r.pos, qp = 0;
  const uint32_t* c = &rs.cigar[r.cig_off];
  const uint8_t* s = &rs.seq[r.seq_off];
  const uint8_t* q = &rs.qual[r.seq_off];
  for (uint32_t k = 0; k < r.n_cig; k++) {
    int op = c[k] & 0xf;
    int32_t l = (int32_t)(c[k] >> 4);
    if (rp >= we + 200) break;
    if (op == C_M || op == C_EQ || op == C_X) {
      int32_t a = std::max(rp, ws), b = std::min(rp + l, we);
      for (int32_t p = a; p < b; p++) {
        uint8_t base = s[qp + (p - rp)];
        if (base < 4 && base != G.ref_code[p] && q[qp + (p - rp)] >= min_bq) {
          Allele al;
          al.pos = p;
          al.rlen = 1;
          al.alt = std::string(1, kBases[base]);
          ev.push_back(al);
        }
      }
      rp += l;
      qp += l;
    } else if (op == C_I) {
      if (rp >= ws - 50 && rp <= we + 50) {
        Allele al;
        al.pos = rp;
        al.rlen = 0;
        al.alt.resize(l);
        for (int i = 0; i < l; i++) al.alt[i] = kBases[s[qp + i]];
        left_normalize(al);
        ev.push_back(al);
      }
      qp += l;
    } else if (op == C_D) {
      if (rp + l >= ws - 50 && rp <= we + 50) {
        Allele al;
        al.pos = rp;
        al.rlen = l;
        left_normalize(al);
        ev.push_back(al);
      }
      rp += l;
    } else if (op == C_N) {
      rp += l;
    } else if (op == C_S) {
      qp += l;
    }
  }
}

// ------------------------------------------------------------------ output records
struct OutRec {
  int32_t pos;  // 0-based of VCF POS
  std::string line;
};

static std::string fmt_qual(double q) {
  char b[32];
  if (q > 9999) q = 9999;
  snprintf(b, sizeof(b), "%.2f", q);
  return b;
}

// Build a VCF record from 1 or 2 alleles (2 => overlapping het alleles, GT 1/2)
static OutRec make_record(const std::vector<Allele>& als, const std::vector<int>& gt, double qual, int gq, int dp,
                          const std::string& info, bool filt_pass) {
  int32_t P = INT32_MAX, Q = INT32_MIN;
  bool need_anchor = false;
  for (const auto& a : als) {
    P = std::min(P, a.pos);
    Q = std::max(Q, a.rend());
    if (a.is_indel() || a.rlen == 0) need_anchor = true;
  }
  if (!need_anchor) {
    // all equal-length substitutions: check they all span [P,Q)
    for (const auto& a : als)
      if (a.pos != P || a.rend() != Q) need_anchor = false;
  }
  int32_t start = need_anchor ? P - 1 : P;
  std::string REF = G.ref_seq.substr(start, Q - start);
  std::vector<std::string> ALTS;
  for (const auto& a : als) {
    std::string s = G.ref_seq.substr(start, a.pos - start) + a.alt + G.ref_seq.substr(a.rend(), Q - a.rend());
    ALTS.push_back(s);
  }
  std::string alt_field;
  for (size_t i = 0; i < ALTS.size(); i++) {
    if (i) alt_field += ",";
    alt_field += ALTS[i];
  }
  char gtb[16];
  snprintf(gtb, sizeof(gtb), "%d/%d", gt[0], gt[1]);
  OutRec o;
  o.pos = start;
  o.line = "chr20\t" + std::to_string(start + 1) + "\t.\t" + REF + "\t" + alt_field + "\t" + fmt_qual(qual) + "\t" +
           (filt_pass ? "PASS" : "LowQual") + "\t" + (info.empty() ? "." : info) + "\tGT:GQ:DP\t" + gtb + ":" +
           std::to_string(gq) + ":" + std::to_string(dp);
  return o;
}

// Build a VCF record whose ALT alleles are combinations of non-conflicting
// alleles (one combination per haplotype carrying something).
static OutRec make_record_combos(const std::vector<std::vector<Allele>>& combos, const std::vector<int>& gt, double qual,
                                 int gq, int dp, const std::string& info, bool filt_pass) {
  int32_t P = INT32_MAX, Q = INT32_MIN;
  bool need_anchor = false;
  for (const auto& cmb : combos)
    for (const auto& a : cmb) {
      P = std::min(P, a.pos);
      Q = std::max(Q, a.rend());
      if (a.is_indel() || a.rlen == 0) need_anchor = true;
    }
  std::vector<std::string> alts;
  int32_t start = need_anchor ? P - 1 : P;
  for (const auto& cmb : combos) {
    std::string sq;
    int32_t p = start;
    for (const auto& a : cmb) {
      sq += G.ref_seq.substr(p, a.pos - p);
      sq += a.alt;
      p = a.rend();
    }
    sq += G.ref_seq.substr(p, Q - p);
    alts.push_back(sq);
  }
  std::string REF = G.ref_seq.substr(start, Q - start);
  // all combinations equal-length substitutions: trim shared flanks is unnecessary (P/Q tight)
  std::string alt_field;
  for (size_t i = 0; i < alts.size(); i++) {
    if (i) alt_field += ",";
    alt_field += alts[i];
  }
  char gtb[16];
  snprintf(gtb, sizeof(gtb), "%d/%d", gt[0], gt[1]);
  OutRec o;
  o.pos = start;
  o.line = "chr20\t" + std::to_string(start + 1) + "\t.\t" + REF + "\t" + alt_field + "\t" + fmt_qual(qual) + "\t" +
           (filt_pass ? "PASS" : "LowQual") + "\t" + (info.empty() ? "." : info) + "\tGT:GQ:DP\t" + gtb + ":" +
           std::to_string(gq) + ":" + std::to_string(dp);
  return o;
}

// ------------------------------------------------------------------ chunk processing
struct Obs {
  uint64_t name;
  uint8_t base;
  uint8_t bq;
  uint8_t mq;
  uint8_t strand;
  uint8_t proper;
  uint16_t nmm;
  int32_t len;
  int ri;
};

static inline double phred_to_err(int q) { return std::pow(10.0, -q / 10.0); }

// QUAL threshold adapted to the local (chunk median) depth.
static thread_local double tl_min_qual = 20.0;

// Threshold for a site with `dp` informative reads: the chunk threshold, lowered
// where the local depth is low (optional).
static double site_min_qual(int dp);

// Read-backed phasing of long reads: het SNV markers are phased greedily
// through the reads that cover them; every read gets a signed agreement score
// per phase block, turned into P(read comes from haplotype A).
struct Phasing {
  bool active = false;
  double lambda = 1.0;
  std::vector<int32_t> mpos;
  std::vector<int> mblock;
  std::vector<int8_t> mphase;
  std::vector<std::vector<std::pair<int, int>>> rscore;  // per read: (block, score)

  static double w_of(double s, double lambda) {
    double w = 1.0 / (1.0 + std::pow(10.0, -lambda * s));
    return std::min(0.97, std::max(0.03, w));
  }
  bool score_of(int ri, int block, int& sc) const {
    for (auto& bs : rscore[ri])
      if (bs.first == block) {
        sc = bs.second;
        return true;
      }
    return false;
  }
  // block relevant for position x and read ri (nearest markers on both sides)
  bool block_at(int ri, int32_t x, int& block, int& sc) const {
    if (!active || mpos.empty() || ri >= (int)rscore.size()) return false;
    size_t k = std::lower_bound(mpos.begin(), mpos.end(), x) - mpos.begin();
    int best_abs = -1;
    for (size_t c : {k, k - 1, k + 1, k - 2}) {
      if (c >= mpos.size()) continue;
      int s2;
      if (score_of(ri, mblock[c], s2) && std::abs(s2) > best_abs) {
        best_abs = std::abs(s2);
        block = mblock[c];
        sc = s2;
      }
    }
    return best_abs >= 0;
  }
  double weight(int ri, int32_t x) const {
    int b, sc;
    if (!block_at(ri, x, b, sc)) return 0.5;
    return w_of(sc, lambda);
  }
};

struct Marker {
  int32_t pos;
  std::vector<std::pair<int, int8_t>> obs;  // (read index, allele 0/1)
};

static void run_phasing(std::vector<Marker>& mk, int nreads, Phasing& ph) {
  ph.active = true;
  ph.mpos.clear();
  ph.mblock.clear();
  ph.mphase.clear();
  ph.rscore.assign(nreads, {});
  std::vector<int> rb(nreads, -1), rsc(nreads, 0);
  int cur = -1;
  for (auto& m : mk) {
    double v0 = 0, v1 = 0;
    for (auto& o : m.obs) {
      int r = o.first;
      if (rb[r] != cur || rsc[r] == 0) continue;
      bool onA = rsc[r] > 0;
      int aA = onA ? o.second : 1 - o.second;
      double wgt = std::min(std::abs(rsc[r]), 4);
      if (aA) v1 += wgt;
      else v0 += wgt;
    }
    bool link = (v0 + v1) >= 2 && std::min(v0, v1) <= 0.25 * (v0 + v1);
    int phase = 0;
    if (!link) cur++;
    else phase = v1 > v0 ? 1 : 0;
    ph.mpos.push_back(m.pos);
    ph.mblock.push_back(cur);
    ph.mphase.push_back((int8_t)phase);
    for (auto& o : m.obs) {
      int r = o.first;
      if (rb[r] != cur) {
        if (rb[r] >= 0 && rsc[r] != 0) ph.rscore[r].push_back({rb[r], rsc[r]});
        rb[r] = cur;
        rsc[r] = 0;
      }
      rsc[r] += (o.second == phase) ? 1 : -1;
    }
  }
  for (int r = 0; r < nreads; r++)
    if (rb[r] >= 0 && rsc[r] != 0) ph.rscore[r].push_back({rb[r], rsc[r]});
}

struct SiteCall {
  bool called = false;
  int ga = 0, gb = 0;
  double gq = 0, qual = 0;
  bool pass = false;
  int ref_n = 0, alt_n = 0, alt_rev = 0;
};

struct Worker {
  BgzfReader bg;
  ReadSet rs;
  PairHMM hmm;
  LoadStats st;
  std::vector<OutRec> out;
  // pileup arrays
  std::vector<uint32_t> cnt[4];
  std::vector<uint32_t> depth;
  std::unordered_map<std::string, IndelAgg> indels;
  std::unordered_map<std::string, Allele> indel_allele;
  double t_load = 0, t_pile = 0, t_geno = 0;
  uint64_t n_hmm = 0, n_clusters = 0, hmm_cells = 0;
  double chunk_depth = 30.0;
  Phasing ph;

  void process_chunk(int32_t S, int32_t E);
  void merge_fuzzy_indels();
  void add_indel_obs(const Allele& al, const Read& r, int qmin) {
    std::string key = indel_key(al);
    auto& ag = indels[key];
    if (ag.count == 0) indel_allele[key] = al;
    ag.count++;
    ag.fwd += r.reverse() ? 0 : 1;
    ag.qsum += qmin;
  }
  void pileup(int32_t W0, int32_t W1, std::vector<Candidate>& cands);
  void genotype_cluster(std::vector<Candidate>& cl, const std::vector<int>& active, int32_t S, int32_t E);
};

// Union of short tandem repeat tracts (period 1-6) touching the boundary
// between ref positions p-1 and p; returns [a, b) (a == b == p if none).
static void repeat_extent(int32_t p, int32_t& a, int32_t& b) {
  const std::string& ref = G.ref_seq;
  int32_t L = G.ref_len;
  a = p;
  b = p;
  for (int k = 1; k <= 6; k++) {
    for (int32_t c : {p, p - 1}) {
      if (c < 0 || c + k > L) continue;
      int32_t lo = c, hi = c + k;
      while (lo > 0 && ref[lo - 1] == ref[lo - 1 + k]) lo--;
      while (hi < L && ref[hi] == ref[hi - k]) hi++;
      int need = (k == 1) ? 4 : 2 * k + 1;
      if (hi - lo >= need && hi - lo < 2000) {
        a = std::min(a, lo);
        b = std::max(b, hi);
      }
    }
  }
}

static inline std::string trim_allele(Allele& al) {
  // trim common suffix/prefix of ref[pos, pos+rlen) and alt
  const std::string& ref = G.ref_seq;
  while (al.rlen > 0 && !al.alt.empty() && ref[al.pos + al.rlen - 1] == al.alt.back()) {
    al.rlen--;
    al.alt.pop_back();
  }
  size_t k = 0;
  while ((int)k < al.rlen && k < al.alt.size() && ref[al.pos + k] == al.alt[k]) k++;
  al.pos += (int32_t)k;
  al.rlen -= (int32_t)k;
  al.alt.erase(0, k);
  return "";
}

// Derive an indel/complex allele from a soft-clipped read end by anchoring the
// clipped sequence on the reference beyond the local repeat.
static bool clip_allele(const uint8_t* clip, int clen, int32_t p, bool right, Allele& out) {
  const std::string& ref = G.ref_seq;
  const int K = 12;
  if (clen < K + 1) return false;
  std::string c(clen, 'N');
  for (int i = 0; i < clen; i++) c[i] = kBases[clip[i]];
  int32_t a, b;
  repeat_extent(p, a, b);
  if (right) {
    int32_t q = std::max(b, p);
    if (q + K > G.ref_len) return false;
    std::string anchor = ref.substr(q, K);
    if (anchor.find('N') != std::string::npos) return false;
    size_t o = c.find(anchor);
    if (o == std::string::npos) return false;
    if (c.find(anchor, o + 1) != std::string::npos) return false;  // ambiguous
    out.pos = p;
    out.rlen = q - p;
    out.alt = c.substr(0, o);
  } else {
    int32_t q = std::min(a, p);
    if (q - K < 0) return false;
    std::string anchor = ref.substr(q - K, K);
    if (anchor.find('N') != std::string::npos) return false;
    size_t o = c.rfind(anchor);
    if (o == std::string::npos) return false;
    if (o > 0 && c.rfind(anchor, o - 1) != std::string::npos) return false;
    size_t e = o + K;
    out.pos = q;
    out.rlen = p - q;
    out.alt = c.substr(e);
  }
  if ((int)out.alt.size() == out.rlen && out.alt == ref.substr(out.pos, out.rlen)) return false;
  if (out.alt.find('N') != std::string::npos) return false;
  trim_allele(out);
  if (out.rlen == 0 && out.alt.empty()) return false;
  if (out.rlen > 0 && !out.alt.empty()) return false;  // keep pure indels only
  if (out.rlen + (int)out.alt.size() < 3) return false;  // small events come from CIGARs
  if (out.rlen > 200) return false;
  left_normalize(out);
  return true;
}

// Long reads: observations of the same larger indel differ by sequencing
// errors (inserted bases, boundary shifts). Group similar events (position
// within 6 bp, length within 15%) and add a consensus allele carrying the
// group's total support (column-wise majority over events of the modal length).
void Worker::merge_fuzzy_indels() {
  struct Ev {
    int32_t pos;
    bool ins;
    int len;
    int count;
    const std::string* key;
  };
  std::vector<Ev> ev;
  for (auto& kv : indels) {
    const Allele& a = indel_allele[kv.first];
    bool ins = a.rlen == 0;
    int len = ins ? (int)a.alt.size() : a.rlen;
    if (len < 4 || !(ins || a.alt.empty())) continue;
    ev.push_back({a.pos, ins, len, kv.second.count, &kv.first});
  }
  std::sort(ev.begin(), ev.end(), [](const Ev& x, const Ev& y) {
    if (x.ins != y.ins) return x.ins < y.ins;
    return x.pos < y.pos;
  });
  std::vector<char> used(ev.size(), 0);
  std::vector<std::pair<Allele, IndelAgg>> add;
  for (size_t i = 0; i < ev.size(); i++) {
    if (used[i]) continue;
    std::vector<size_t> grp = {i};
    used[i] = 1;
    for (size_t j = i + 1; j < ev.size() && ev[j].ins == ev[i].ins && ev[j].pos <= ev[i].pos + 6; j++) {
      if (used[j]) continue;
      int a = ev[i].len, b = ev[j].len;
      if (std::abs(a - b) <= std::max(1, (int)(0.15 * std::max(a, b)))) {
        grp.push_back(j);
        used[j] = 1;
      }
    }
    if (grp.size() < 2) continue;
    int total = 0;
    std::map<int, int> lenc;
    std::map<int32_t, int> posc;
    for (size_t g : grp) {
      total += ev[g].count;
      lenc[ev[g].len] += ev[g].count;
      posc[ev[g].pos] += ev[g].count;
    }
    int L = 0, best = -1;
    for (auto& kv : lenc)
      if (kv.second > best) {
        best = kv.second;
        L = kv.first;
      }
    int32_t pos = 0;
    best = -1;
    for (auto& kv : posc)
      if (kv.second > best) {
        best = kv.second;
        pos = kv.first;
      }
    Allele cons;
    cons.pos = pos;
    if (ev[i].ins) {
      std::vector<std::array<int, 4>> col(L, std::array<int, 4>{0, 0, 0, 0});
      for (size_t g : grp) {
        if (ev[g].len != L) continue;
        const Allele& a = indel_allele[*ev[g].key];
        for (int k = 0; k < L; k++) {
          int b = base_code(a.alt[k]);
          if (b < 4) col[k][b] += ev[g].count;
        }
      }
      cons.rlen = 0;
      cons.alt.resize(L);
      for (int k = 0; k < L; k++) {
        int bb = 0;
        for (int b = 1; b < 4; b++)
          if (col[k][b] > col[k][bb]) bb = b;
        cons.alt[k] = kBases[bb];
      }
      left_normalize(cons);
    } else {
      cons.rlen = L;
      left_normalize(cons);
    }
    std::string key = indel_key(cons);
    IndelAgg ag;
    ag.count = total;
    add.push_back({cons, ag});
    (void)key;
  }
  for (auto& x : add) {
    std::string key = indel_key(x.first);
    auto it = indels.find(key);
    if (it == indels.end()) {
      indels[key] = x.second;
      indel_allele[key] = x.first;
    } else if (it->second.count < x.second.count) {
      it->second.count = x.second.count;
    }
  }
}

void Worker::pileup(int32_t W0, int32_t W1, std::vector<Candidate>& cands) {
  const Params& P = G.P;
  int32_t W = W1 - W0;
  for (int b = 0; b < 4; b++) cnt[b].assign(W, 0);
  depth.assign(W, 0);
  indels.clear();
  indel_allele.clear();
  for (const Read& r : rs.reads) {
    int32_t rp = r.pos, qp = 0;
    const uint32_t* c = &rs.cigar[r.cig_off];
    const uint8_t* s = &rs.seq[r.seq_off];
    const uint8_t* q = &rs.qual[r.seq_off];
    // first/last aligned op index to skip indels at read edges
    int first_al = -1, last_al = -1;
    for (uint32_t k = 0; k < r.n_cig; k++) {
      int op = c[k] & 0xf;
      if (op == C_M || op == C_EQ || op == C_X) {
        if (first_al < 0) first_al = (int)k;
        last_al = (int)k;
      }
    }
    if (P.clip_candidates && r.n_cig >= 2) {
      const uint8_t* sq = &rs.seq[r.seq_off];
      int k0 = ((c[0] & 0xf) == C_H) ? 1 : 0;
      int kn = ((c[r.n_cig - 1] & 0xf) == C_H) ? (int)r.n_cig - 2 : (int)r.n_cig - 1;
      if (k0 < (int)r.n_cig && (c[k0] & 0xf) == C_S && (int)(c[k0] >> 4) >= P.min_clip && r.pos >= W0 && r.pos < W1) {
        int cl = (int)(c[k0] >> 4);
        Allele al;
        if (clip_allele(sq, cl, r.pos, false, al)) {
          add_indel_obs(al, r, 30);
          if (getenv("VC_DEBUG_CLIP")) fprintf(stderr, "clipL %d %d %s\n", al.pos + 1, al.rlen, al.alt.c_str());
        }
      }
      if (kn > k0 && (c[kn] & 0xf) == C_S && (int)(c[kn] >> 4) >= P.min_clip && r.end >= W0 && r.end < W1) {
        int cl = (int)(c[kn] >> 4);
        Allele al;
        if (clip_allele(sq + (r.len - cl), cl, r.end, true, al)) {
          add_indel_obs(al, r, 30);
          if (getenv("VC_DEBUG_CLIP")) fprintf(stderr, "clipR %d %d %s\n", al.pos + 1, al.rlen, al.alt.c_str());
        }
      }
    }
    // reference range usable for candidates: mask bases next to clipped ends
    int32_t use_lo = r.pos, use_hi = r.end;
    if (P.edge_mask > 0) {
      int op0 = c[0] & 0xf, opn = c[r.n_cig - 1] & 0xf;
      if (op0 == C_S || op0 == C_H) use_lo = r.pos + P.edge_mask;
      if (opn == C_S || opn == C_H) use_hi = r.end - P.edge_mask;
    }
    for (uint32_t k = 0; k < r.n_cig; k++) {
      int op = c[k] & 0xf;
      int32_t l = (int32_t)(c[k] >> 4);
      if (op == C_M || op == C_EQ || op == C_X) {
        int32_t a = std::max(rp, W0), b = std::min(rp + l, W1);
        for (int32_t p = a; p < b; p++) {
          int qi = qp + (p - rp);
          uint8_t base = s[qi];
          depth[p - W0]++;
          if (base < 4 && q[qi] >= P.min_bq && p >= use_lo && p < use_hi) cnt[base][p - W0]++;
        }
        rp += l;
        qp += l;
      } else if (op == C_I) {
        if ((int)k > first_al && (int)k < last_al && rp >= W0 && rp < W1 && rp >= use_lo && rp < use_hi && l <= P.max_cigar_indel) {
          Allele al;
          al.pos = rp;
          al.rlen = 0;
          al.alt.resize(l);
          int qmin = 99;
          bool hasN = false;
          for (int i = 0; i < l; i++) {
            al.alt[i] = kBases[s[qp + i]];
            if (s[qp + i] > 3) hasN = true;
          }
          if (hasN) {
            qp += l;
            continue;
          }
          for (int i = -1; i <= l; i++) {
            int qi = qp + i;
            if (qi >= 0 && qi < r.len) qmin = std::min(qmin, (int)q[qi]);
          }
          left_normalize(al);
          std::string key = indel_key(al);
          auto& ag = indels[key];
          if (ag.count == 0) indel_allele[key] = al;
          ag.count++;
          ag.fwd += r.reverse() ? 0 : 1;
          ag.qsum += qmin;
        }
        qp += l;
      } else if (op == C_D) {
        int32_t a = std::max(rp, W0), b = std::min(rp + l, W1);
        for (int32_t p = a; p < b; p++) depth[p - W0]++;
        if ((int)k > first_al && (int)k < last_al && rp >= W0 && rp < W1 && rp >= use_lo && rp < use_hi && l <= P.max_cigar_indel) {
          Allele al;
          al.pos = rp;
          al.rlen = l;
          left_normalize(al);
          std::string key = indel_key(al);
          auto& ag = indels[key];
          if (ag.count == 0) indel_allele[key] = al;
          ag.count++;
          ag.fwd += r.reverse() ? 0 : 1;
          int qmin = 99;
          for (int i = -1; i <= 0; i++) {
            int qi = qp + i;
            if (qi >= 0 && qi < r.len) qmin = std::min(qmin, (int)q[qi]);
          }
          ag.qsum += qmin;
        }
        rp += l;
      } else if (op == C_N) {
        rp += l;
      } else if (op == C_S) {
        qp += l;
      }
    }
  }
  cands.clear();
  for (int32_t p = W0; p < W1; p++) {
    int i = p - W0;
    uint8_t rb = G.ref_code[p];
    if (rb > 3) continue;
    int dp = cnt[0][i] + cnt[1][i] + cnt[2][i] + cnt[3][i];
    if (dp == 0) continue;
    for (int b = 0; b < 4; b++) {
      if (b == rb) continue;
      int ac = cnt[b][i];
      if (ac >= P.min_alt_count && ac >= P.snv_min_af * dp) {
        Candidate cd;
        cd.a.pos = p;
        cd.a.rlen = 1;
        cd.a.alt = std::string(1, kBases[b]);
        cd.count = ac;
        cd.depth = dp;
        cd.span_s = p;
        cd.span_e = p + 1;
        cands.push_back(cd);
      }
    }
  }
  if (P.fuzzy_indels) merge_fuzzy_indels();
  for (auto& kv : indels) {
    const Allele& al = indel_allele[kv.first];
    if (al.pos < W0 || al.pos >= W1) continue;
    int dp = depth[al.pos - W0];
    if (al.pos > W0) dp = std::max(dp, (int)depth[al.pos - 1 - W0]);
    int ac = kv.second.count;
    if (std::max((int)al.alt.size(), al.rlen) > P.max_indel_len) continue;
    if (ac >= P.min_alt_count && ac >= P.indel_min_af * std::max(dp, 1)) {
      Candidate cd;
      cd.a = al;
      cd.count = ac;
      cd.depth = dp;
      cd.span_s = al.pos;
      cd.span_e = std::max(right_shift_end(al), al.rend());
      cands.push_back(cd);
    }
  }
  std::sort(cands.begin(), cands.end(), [](const Candidate& x, const Candidate& y) {
    if (x.span_s != y.span_s) return x.span_s < y.span_s;
    return x.a < y.a;
  });
}

static double log10_sum_exp(const std::vector<double>& v) {
  double m = -1e300;
  for (double x : v) m = std::max(m, x);
  if (m <= -1e299) return m;
  double s = 0;
  for (double x : v) s += std::pow(10.0, x - m);
  return m + std::log10(s);
}

// log10 prior multiplier of a substitution: transitions are ~4x more likely
// than each transversion (Ti/Tv ~ 2), CpG transitions more again.
static double snv_prior_adj(int32_t p, uint8_t ref, uint8_t alt) {
  const Params& P = G.P;
  if (!P.titv_prior || ref > 3 || alt > 3) return 0.0;
  bool ti = (ref ^ alt) == 2;  // A(0)<->G(2), C(1)<->T(3)
  double l = ti ? std::log10(2.0) : std::log10(0.5);
  if (ti) {
    if (ref == 1 && p + 1 < G.ref_len && G.ref_code[p + 1] == 2) l += std::log10(P.cpg_mult);  // C->T at CpG
    if (ref == 2 && p > 0 && G.ref_code[p - 1] == 1) l += std::log10(P.cpg_mult);              // G->A at CpG
  }
  return l;
}

// GATK-style symmetric strand odds ratio.
static double strand_odds_ratio(int rf, int rr, int af, int ar) {
  double R = ((rf + 1.0) * (ar + 1.0)) / ((rr + 1.0) * (af + 1.0));
  double sym = R + 1.0 / R;
  double refr = std::min(rf + 1.0, rr + 1.0) / std::max(rf + 1.0, rr + 1.0);
  double altr = std::min(af + 1.0, ar + 1.0) / std::max(af + 1.0, ar + 1.0);
  return std::log(sym) + std::log(refr) - std::log(altr);
}

// Genotype a set of SNV candidates at one position using per-read base likelihoods.
// ph: optional phasing (per-read haplotype weights); mk: marker index of this
// site in ph (its own allele is removed from each read's phase score).
static void genotype_site(const ReadSet& rs, const std::vector<int>& active, int32_t p,
                          const std::vector<Candidate>& cs, std::vector<OutRec>& out, const Phasing* ph = nullptr,
                          int mk = -1, SiteCall* call = nullptr, Marker* mout = nullptr) {
  const Params& P = G.P;
  std::vector<uint8_t> alle;
  alle.push_back(G.ref_code[p]);
  for (const auto& c : cs) alle.push_back(base_code(c.a.alt[0]));
  int na = (int)alle.size();
  std::vector<Obs> obs;
  for (int ri : active) {
    const Read& r = rs.reads[ri];
    if (p < r.pos || p >= r.end) continue;
    if (P.geno_edge_mask > 0) {
      const uint32_t* cg = &rs.cigar[r.cig_off];
      int op0 = cg[0] & 0xf, opn = cg[r.n_cig - 1] & 0xf;
      bool clip0 = (op0 == C_S && (int)(cg[0] >> 4) >= P.geno_edge_min_clip) || op0 == C_H;
      bool clipn = (opn == C_S && (int)(cg[r.n_cig - 1] >> 4) >= P.geno_edge_min_clip) || opn == C_H;
      if (clip0 && p - r.pos < P.geno_edge_mask) continue;
      if (clipn && r.end - 1 - p < P.geno_edge_mask) continue;
    }
    int qi = read_index_at(rs, r, p);
    if (qi < 0) continue;
    Obs o;
    o.name = r.name_hash;
    o.base = rs.seq[r.seq_off + qi];
    o.bq = std::min<uint8_t>(rs.qual[r.seq_off + qi], 50);
    o.mq = r.mapq;
    o.strand = r.reverse() ? 1 : 0;
    o.proper = (G.P.platform != PL_ILLUMINA) || (r.flag & 0x2) ? 1 : 0;
    o.nmm = r.nmm;
    o.len = r.end - r.pos;
    o.ri = ri;
    if (o.base > 3) continue;
    obs.push_back(o);
  }
  // merge overlapping mates
  std::sort(obs.begin(), obs.end(), [](const Obs& a, const Obs& b) { return a.name < b.name; });
  std::vector<Obs> m;
  for (size_t i = 0; i < obs.size(); i++) {
    if (i + 1 < obs.size() && obs[i + 1].name == obs[i].name) {
      Obs a = obs[i], b = obs[i + 1];
      Obs k = a.bq >= b.bq ? a : b;
      if (a.base != b.base) {
        int d = std::abs((int)a.bq - (int)b.bq);
        k.bq = (uint8_t)d;
      }
      if (k.bq >= 5) m.push_back(k);
      i++;
    } else {
      m.push_back(obs[i]);
    }
  }
  int ng = na * (na + 1) / 2;
  std::vector<double> glAB(ng, 0.0), glBA(ng, 0.0);
  std::vector<int> ad(na, 0), adr(na, 0), prop(na, 0);
  std::vector<double> mqs(na, 0.0), nmr(na, 0.0), bqs(na, 0.0);
  int dp = 0;
  bool phased = false;
  for (const Obs& o : m) {
    if (o.bq < P.geno_min_bq) continue;
    double e0 = phred_to_err(o.bq);
    int mq = std::min((int)o.mq, 60);
    double pmis = phred_to_err(mq);
    int ai = -1;
    for (int a = 0; a < na; a++)
      if (alle[a] == o.base) ai = a;
    if (ai >= 0) {
      ad[ai]++;
      if (o.strand) adr[ai]++;
      mqs[ai] += std::min((int)o.mq, 60);
      bqs[ai] += o.bq;
      prop[ai] += o.proper;
      double nm = (double)o.nmm - (ai != 0 ? 1.0 : 0.0);
      nmr[ai] += std::max(0.0, nm) * 100.0 / std::max(50, o.len);
    }
    if (mout && (ai == 0 || ai == 1)) mout->obs.push_back({o.ri, (int8_t)ai});
    double w = 0.5;
    if (ph && ph->active) {
      int b, sc;
      if (ph->block_at(o.ri, p, b, sc)) {
        if (mk >= 0 && b == ph->mblock[mk] && (ai == 0 || ai == 1)) sc -= (ai == ph->mphase[mk]) ? 1 : -1;
        w = Phasing::w_of(sc, ph->lambda);
        if (sc == 0) w = 0.5;
      }
      if (w != 0.5) phased = true;
    }
    dp++;
    int g = 0;
    for (int a = 0; a < na; a++)
      for (int b = a; b < na; b++) {
        double pa = (o.base == alle[a]) ? 1 - e0 : e0 / 3;
        double pb = (o.base == alle[b]) ? 1 - e0 : e0 / 3;
        // error floors: hom-alt explaining a ref base / hom-ref explaining an alt base
        if (a == b && a != 0 && o.base == alle[0]) pa = pb = e0 / 3 + P.err_floor;
        if (a == 0 && b == 0 && o.base != alle[0]) pa = pb = e0 / 3 + P.err_floor_ref;
        double lab = (1 - pmis) * (w * pa + (1 - w) * pb) + pmis * 0.25;
        double lba = (1 - pmis) * (w * pb + (1 - w) * pa) + pmis * 0.25;
        glAB[g] += std::log10(lab);
        glBA[g] += std::log10(lba);
        g++;
      }
  }
  std::vector<double> gl(ng);
  for (int i = 0; i < ng; i++) {
    if (!phased) {
      gl[i] = glAB[i];
    } else {
      double mx = std::max(glAB[i], glBA[i]);
      gl[i] = mx + std::log10(0.5 * std::pow(10.0, glAB[i] - mx) + 0.5 * std::pow(10.0, glBA[i] - mx));
    }
  }
  std::vector<double> post(ng);
  int g = 0;
  double lh = std::log10(P.het_snv);
  std::vector<double> adj(na, 0.0);
  for (int a = 1; a < na; a++) adj[a] = snv_prior_adj(p, alle[0], alle[a]);
  for (int a = 0; a < na; a++)
    for (int b = a; b < na; b++) {
      double pr;
      if (a == 0 && b == 0) pr = 0;
      else if (a == 0) pr = lh + adj[b];
      else if (a == b) pr = lh + std::log10(0.5) + adj[a];
      else pr = 2 * lh + adj[a] + adj[b];
      post[g] = gl[g] + pr;
      g++;
    }
  double tot = log10_sum_exp(post);
  int best = 0;
  for (int i = 1; i < ng; i++)
    if (post[i] > post[best]) best = i;
  if (best == 0) return;
  double p_ref = post[0] - tot;
  double qual = -10.0 * p_ref;
  std::vector<double> others;
  for (int i = 0; i < ng; i++)
    if (i != best) others.push_back(post[i]);
  double gq = -10.0 * (log10_sum_exp(others) - tot);
  if (gq > 99) gq = 99;
  int ga = 0, gb = 0;
  g = 0;
  for (int a = 0; a < na; a++)
    for (int b = a; b < na; b++) {
      if (g == best) {
        ga = a;
        gb = b;
      }
      g++;
    }
  if (qual < site_min_qual(dp)) return;
  int alt_i = gb;
  double sor = strand_odds_ratio(ad[0] - adr[0], adr[0], ad[alt_i] - adr[alt_i], adr[alt_i]);
  auto mean = [](double s, int n) { return n > 0 ? s / n : -1.0; };
  double mqa = mean(mqs[alt_i], ad[alt_i]), mqr = mean(mqs[0], ad[0]);
  double ppa = mean(prop[alt_i], ad[alt_i]), ppr = mean(prop[0], ad[0]);
  double nma = mean(nmr[alt_i], ad[alt_i]), nmrf = mean(nmr[0], ad[0]);
  int art = 0;
  if (mqa >= 0 && mqr >= 0 && mqr - mqa > P.art_mq_diff) art++;
  if (ppa >= 0 && ppr >= 0 && ppr - ppa > P.art_pp_diff) art++;
  if (nma >= 0 && nmrf >= 0 && nma - nmrf > P.art_nm_diff) art++;
  char feat[200];
  double bqa = mean(bqs[alt_i], ad[alt_i]), bqr = mean(bqs[0], ad[0]);
  snprintf(feat, sizeof(feat), ";MQA=%.1f;MQR=%.1f;PPA=%.2f;PPR=%.2f;NMA=%.2f;NMR=%.2f;BQA=%.1f;BQR=%.1f%s", mqa, mqr,
           ppa, ppr, nma, nmrf, bqa, bqr, phased ? ";PH" : "");
  bool pass = sor <= P.max_sor;
  if (art >= 2) pass = false;
  // reads from an unrepresented paralog: alt reads carry many other mismatches
  // and the allele fraction is below a clean het
  {
    double af_alt = ad[alt_i] / (double)std::max(1, ad[0] + ad[alt_i]);
    if (ga == 0 && nma >= 0 && nmrf >= 0 && nma - nmrf > P.para_nm_diff && af_alt < P.para_max_af) pass = false;
  }
  // two-colour chemistry error: alt support on one strand only, sequenced right
  // after a G run (in read direction)
  if (P.platform == PL_ILLUMINA && ga == 0 && P.polyg_filter) {
    int af_ = ad[alt_i] - adr[alt_i], ar_ = adr[alt_i];
    int rf_ = ad[0] - adr[0], rr_ = adr[0];
    int gf = 0, cr = 0;
    for (int k = 1; k <= 5; k++) {
      if (p - k >= 0 && G.ref_seq[p - k] == 'G') gf++;
      if (p + k < G.ref_len && G.ref_seq[p + k] == 'C') cr++;
    }
    if ((ar_ == 0 && af_ > 0 && rr_ >= 2 && gf >= 4) || (af_ == 0 && ar_ > 0 && rf_ >= 2 && cr >= 4)) pass = false;
  }
  // long reads come from either strand at random: a het supported by one strand
  // only (SOR > 4.5, i.e. ~10+ alt reads all on one strand) is a systematic error
  if (P.platform != PL_ILLUMINA && ga == 0 && sor > P.lr_max_sor) pass = false;
  // systematic sequencing error: strand-biased support from lower-quality bases
  if (P.platform == PL_ILLUMINA && ga == 0 && ad[alt_i] >= 3 && dp >= 15 && sor > P.sb_sor && bqa >= 0 && bqa < P.sb_bqa) pass = false;
  if (call) {
    call->called = true;
    call->ga = ga;
    call->gb = gb;
    call->gq = gq;
    call->qual = qual;
    call->pass = pass;
    call->ref_n = ad[0];
    call->alt_n = ad[alt_i];
    call->alt_rev = adr[alt_i];
  }
  std::vector<Allele> als;
  std::vector<int> gt;
  char info[160];
  if (ga == 0) {
    als.push_back(cs[gb - 1].a);
    gt = {0, 1};
    snprintf(info, sizeof(info), "AD=%d,%d;SOR=%.2f", ad[0], ad[gb], sor);
  } else if (ga == gb) {
    als.push_back(cs[ga - 1].a);
    gt = {1, 1};
    snprintf(info, sizeof(info), "AD=%d,%d;SOR=%.2f", ad[0], ad[ga], sor);
  } else {
    als.push_back(cs[ga - 1].a);
    als.push_back(cs[gb - 1].a);
    gt = {1, 2};
    snprintf(info, sizeof(info), "AD=%d,%d,%d;SOR=%.2f", ad[0], ad[ga], ad[gb], sor);
  }
  out.push_back(make_record(als, gt, qual, (int)gq, dp, std::string(info) + feat, pass));
}

// ------------------------------------------------------------------ haplotype genotyping of a cluster
struct Hap {
  std::vector<int> alle;  // indices into cluster candidates
  std::string seq;
  std::vector<uint8_t> code;
};

// Per-read probability of an indel error inside a repeat tract of `period`
// bases repeated `copies` times (period 1 = homopolymer of length copies).
static double tract_error(int period, int copies) {
  const Params& P = G.P;
  double l, cap;
  if (P.platform == PL_ILLUMINA) {
    l = -4.5 + 0.2 * (copies - 1);
    cap = -1.0;
  } else if (P.platform == PL_HIFI) {
    if (period == 1) l = -3.3 + 0.17 * (copies - 1);
    else l = -3.6 + 0.25 * (copies - 1);
    cap = -0.6;
  } else {
    if (period == 1) l = -2.3 + 0.2 * (copies - 1);
    else l = -2.8 + 0.25 * (copies - 1);
    cap = -0.4;
  }
  if (G.calib_ok && period >= (P.platform == PL_ILLUMINA ? 2 : 1) && period <= 4) {
    int u = std::min(copies, period == 1 ? 30 : 15);
    if (u >= 2 && G.calib_has[period][u]) {
      double c = G.calib_l10[period][u];
      // stay within 1.5 orders of magnitude of the platform model
      l = std::max(l - 1.5, std::min(l + 1.5, c));
    }
  }
  if (l > cap) l = cap;
  return std::pow(10.0, l);
}

// Gap-open / gap-continuation probabilities per haplotype position from the
// repeat tracts it lies in. Inside a tract of period k the continuation is
// raised so that whole-unit gaps dominate; the open probability is scaled so
// that the per-read probability of a unit indel error equals tract_error().
static void tract_gop(const std::vector<uint8_t>& y, std::vector<double>& goI, std::vector<double>& goD,
                      std::vector<double>& gc) {
  const Params& P = G.P;
  int m = (int)y.size();
  double base = tract_error(1, 1) / 4.0;
  goI.assign(m, base);
  goD.assign(m, base);
  gc.assign(m, P.gcp);
  for (int period = 1; period <= 6; period++) {
    int i = 0;
    while (i + period <= m) {
      int j = i + period;
      while (j < m && y[j] == y[j - period]) j++;
      int len = j - i;
      int copies = len / period;
      bool valid = (period == 1) ? copies >= 2 : (copies >= 2 && len >= 2 * period + (period <= 2 ? 1 : 0));
      if (period > 1 && valid) {
        bool homo = true;
        for (int k = 1; k < period; k++)
          if (y[i + k] != y[i]) homo = false;
        if (homo) valid = false;
        for (int d = 1; d < period && valid; d++) {
          if (period % d) continue;
          bool per = true;
          for (int k = d; k < period; k++)
            if (y[i + k] != y[i + k - d]) per = false;
          if (per) valid = false;
        }
      }
      if (valid) {
        double e = tract_error(period, copies);
        double c = (period == 1) ? P.gcp : std::max(P.gcp, P.str_gcp);
        double g = e / (2.0 * (len + 1)) / (std::pow(c, period - 1) * (1 - c));
        // long reads under-call long homopolymers: deletions dominate
        double df = 0.5;
        if (period == 1 && P.platform != PL_ILLUMINA && len >= 6) df = P.hp_del_frac;
        double gI = std::min(0.15, 2.0 * g * (1.0 - df)), gD = std::min(0.15, 2.0 * g * df);
        int a = std::max(0, i - 1), b = std::min(m, j);
        for (int k = a; k < b; k++) {
          if (gI > goI[k]) goI[k] = gI;
          if (gD > goD[k]) goD[k] = gD;
          if (c > gc[k]) gc[k] = c;
        }
        i = (period == 1) ? j : i + 1;
      } else {
        i++;
      }
    }
  }
}

// log10 of the per-locus indel polymorphism rate of a repeat tract (period k,
// `units` copies), fitted to per-locus truth rates on the dev slice.
static double repeat_poly_rate_log10(int k, double units) {
  double l;
  if (k == 1) {
    if (units <= 4) l = -2.77;
    else if (units <= 10) l = -2.77 + 0.35 * (units - 4);
    else l = -0.67 + 0.06 * (units - 10);
  } else if (k == 2) {
    if (units <= 3) l = -2.47;
    else l = -2.47 + 0.45 * (units - 3);
  } else if (k == 3) {
    if (units <= 4) l = -3.0;
    else if (units < 8) l = -2.0;
    else l = -1.0;
  } else {
    if (units <= 2) l = -2.5;
    else l = -1.37 + 0.55 * (units - 3);
  }
  return std::min(l, -0.3);
}

static int smallest_period(const std::string& u) {
  int n = (int)u.size();
  for (int k = 1; k < n; k++) {
    if (n % k) continue;
    bool ok = true;
    for (int i = k; i < n && ok; i++)
      if (u[i] != u[i - k]) ok = false;
    if (ok) return k;
  }
  return n;
}

// Prior (log10, het) of a candidate allele given its repeat context.
static double indel_prior_log10(const Candidate& c) {
  const Params& P = G.P;
  const Allele& a = c.a;
  if (a.is_snv()) return std::log10(P.het_snv) + snv_prior_adj(a.pos, G.ref_code[a.pos], base_code(a.alt[0]));
  double base = std::log10(P.het_indel);
  if (!P.repeat_prior) return base;
  bool pure_del = a.rlen > 0 && a.alt.empty(), pure_ins = a.rlen == 0 && !a.alt.empty();
  if (!pure_del && !pure_ins) return base;
  std::string u = pure_del ? G.ref_seq.substr(a.pos, a.rlen) : a.alt;
  int d = (int)u.size();
  int T = c.span_e - c.span_s;  // bases over which the indel can slide
  if (pure_ins) T = c.span_e - c.span_s;
  else T = c.span_e - c.span_s;
  if (T <= d) return base;
  int k = smallest_period(u);
  if (k > 6) return base;
  double units = (double)T / k;
  double r = repeat_poly_rate_log10(k, units) + std::log10(P.repeat_prior_frac);
  return std::max(base, std::min(r, std::log10(0.15)));
}

void Worker::genotype_cluster(std::vector<Candidate>& cl, const std::vector<int>& active, int32_t S, int32_t E) {
  const Params& P = G.P;
  (void)S;
  (void)E;
  n_clusters++;
  int32_t cs = INT32_MAX, ce = INT32_MIN;
  for (auto& c : cl) {
    cs = std::min(cs, c.span_s);
    ce = std::max(ce, c.span_e);
  }
  // runtime guard: very long clusters (long satellites) keep only their strongest
  // candidates until the span is acceptable
  while (ce - cs > P.max_cluster_span && cl.size() > 1) {
    size_t worst = 0;
    for (size_t k = 1; k < cl.size(); k++)
      if (cl[k].count < cl[worst].count) worst = k;
    cl.erase(cl.begin() + worst);
    cs = INT32_MAX;
    ce = INT32_MIN;
    for (auto& c : cl) {
      cs = std::min(cs, c.span_s);
      ce = std::max(ce, c.span_e);
    }
  }
  if (ce - cs > P.max_cluster_span) {
    // a single candidate with a huge span: limit the window around it
    ce = std::min(ce, cs + P.max_cluster_span);
    if (cl[0].a.rend() > ce) return;
  }
  int32_t ws = std::max(0, cs - P.flank), we = std::min(G.ref_len, ce + P.flank);
  int32_t hs = std::max(0, ws - P.hap_ext), he = std::min(G.ref_len, we + P.hap_ext);
  int nc = (int)cl.size();
  // ---- haplotype candidates from read support patterns
  std::vector<int> seg_reads;
  std::vector<std::pair<int, int>> segs;
  std::map<std::vector<int>, int> patterns;
  std::vector<Allele> ev;
  std::vector<uint64_t> names;
  for (int ri : active) {
    const Read& r = rs.reads[ri];
    if (r.end <= ws || r.pos >= we) continue;
    int qs, qe;
    if (!read_segment(rs, r, ws, we, qs, qe, P.platform == PL_ILLUMINA)) continue;
    if (qe - qs < 8) continue;
    seg_reads.push_back(ri);
    segs.push_back({qs, qe});
    read_events(rs, r, ws, we, ev, P.min_bq);
    std::vector<int> pat;
    for (int k = 0; k < nc; k++) {
      for (const auto& e : ev)
        if (e == cl[k].a) {
          pat.push_back(k);
          break;
        }
    }
    if (!pat.empty()) patterns[pat]++;
  }
  if (seg_reads.empty()) return;
  // build haplotype list: reference, every single candidate, then read-supported
  // multi-allele patterns (>= 2 reads) by support; the top 4 patterns are always
  // kept, further ones while fewer than max_haps haplotypes exist
  std::vector<std::vector<int>> hl;
  hl.push_back({});
  for (int k = 0; k < nc; k++) hl.push_back({k});
  std::vector<std::pair<int, std::vector<int>>> pv;
  for (auto& kv : patterns)
    if (kv.first.size() > 1 && kv.second >= 2) pv.push_back({kv.second, kv.first});
  std::stable_sort(pv.begin(), pv.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
  for (size_t x = 0; x < pv.size(); x++) {
    if (x >= 4 && (int)hl.size() >= P.max_haps) break;
    hl.push_back(pv[x].second);
  }
  // small clusters: all compatible pairs
  if (nc <= 4) {
    for (int a = 0; a < nc; a++)
      for (int b = a + 1; b < nc; b++) {
        if (alleles_conflict(cl[a].a, cl[b].a)) continue;
        std::vector<int> v = {a, b};
        if (std::find(hl.begin(), hl.end(), v) == hl.end()) hl.push_back(v);
      }
  }
  // materialize
  std::vector<Hap> haps;
  for (auto& h : hl) {
    // check compatibility
    bool ok = true;
    for (size_t i = 0; i < h.size() && ok; i++)
      for (size_t j = i + 1; j < h.size(); j++)
        if (alleles_conflict(cl[h[i]].a, cl[h[j]].a)) {
          ok = false;
          break;
        }
    if (!ok) continue;
    std::vector<int> hh = h;
    std::sort(hh.begin(), hh.end(), [&](int x, int y) { return cl[x].a < cl[y].a; });
    std::string s;
    int32_t p = hs;
    bool bad = false;
    for (int k : hh) {
      const Allele& a = cl[k].a;
      if (a.pos < p || a.rend() > he) {
        bad = true;
        break;
      }
      s += G.ref_seq.substr(p, a.pos - p);
      s += a.alt;
      p = a.rend();
    }
    if (bad) continue;
    s += G.ref_seq.substr(p, he - p);
    bool dup = false;
    for (auto& x : haps)
      if (x.seq == s) {
        dup = true;
        break;
      }
    if (dup) continue;
    Hap H;
    H.alle = hh;
    H.seq = s;
    H.code.resize(s.size());
    for (size_t i = 0; i < s.size(); i++) H.code[i] = base_code(s[i]);
    haps.push_back(H);
  }
  int nh = (int)haps.size();
  if (nh < 2) return;
  // ---- gap penalties per haplotype position (homopolymer aware)
  std::vector<std::vector<double>> gopsI(nh), gopsD(nh), gcps(nh);
  for (int h = 0; h < nh; h++) tract_gop(haps[h].code, gopsI[h], gopsD[h], gcps[h]);
  double mm = 1.0 - 2.0 * tract_error(1, 1) / 4.0;
  // ---- read likelihoods
  int nr = (int)seg_reads.size();
  // dedupe mates: keep one segment per name (longer one)
  std::vector<int> keep(nr, 1);
  {
    std::vector<std::pair<uint64_t, int>> nm;
    for (int i = 0; i < nr; i++) nm.push_back({rs.reads[seg_reads[i]].name_hash, i});
    std::sort(nm.begin(), nm.end());
    for (size_t i = 0; i + 1 < nm.size(); i++)
      if (nm[i].first == nm[i + 1].first) {
        int a = nm[i].second, b = nm[i + 1].second;
        int la = segs[a].second - segs[a].first, lb = segs[b].second - segs[b].first;
        if (la >= lb) keep[b] = 0;
        else keep[a] = 0;
      }
  }
  std::vector<std::vector<double>> L;  // [read][hap] log10
  std::vector<int> used;
  std::vector<uint8_t> qbuf;
  // work budget: estimated pair-HMM cells; if exceeded, use an evenly spaced
  // subset of the reads (runtime guard for large noisy clusters)
  int stride = 1;
  {
    double hap_cells = 0, seg_cells = 0;
    int nk = 0;
    for (int h = 0; h < nh; h++) hap_cells += (double)haps[h].code.size();
    for (int i = 0; i < nr; i++)
      if (keep[i]) {
        seg_cells += segs[i].second - segs[i].first;
        nk++;
      }
    double est = seg_cells * hap_cells;
    if (est > P.max_cluster_cells && nk > 0) {
      int target = std::max(20, (int)(nk * P.max_cluster_cells / est));
      stride = std::max(1, nk / target);
    }
  }
  int kept_seen = 0;
  for (int i = 0; i < nr; i++) {
    if (!keep[i]) continue;
    if ((kept_seen++ % stride) != 0) continue;
    if ((int)used.size() >= P.max_reads_cluster) break;
    const Read& r = rs.reads[seg_reads[i]];
    int qs = segs[i].first, qe = segs[i].second;
    const uint8_t* x = &rs.seq[r.seq_off + qs];
    qbuf.assign(&rs.qual[r.seq_off + qs], &rs.qual[r.seq_off + qe]);
    for (auto& qq : qbuf) qq = std::min<uint8_t>(qq, (uint8_t)P.hmm_max_bq);
    std::vector<double> lr(nh);
    for (int h = 0; h < nh; h++) {
      hmm_cells += (uint64_t)(qe - qs) * haps[h].code.size();
      lr[h] = hmm.log10_prob(x, qbuf.data(), qe - qs, haps[h].code.data(), (int)haps[h].code.size(),
                             gopsI[h].data(), gopsD[h].data(), gcps[h].data(), mm);
      n_hmm++;
    }
    // mapping quality cap
    double mx = *std::max_element(lr.begin(), lr.end());
    double cap = std::min(std::min((int)r.mapq, 60) / 10.0, P.read_cap);
    for (int h = 0; h < nh; h++) lr[h] = std::max(lr[h], mx - cap);
    L.push_back(lr);
    used.push_back(seg_reads[i]);
  }
  int nu = (int)L.size();
  if (nu == 0) return;
  // ---- genotype over haplotype pairs
  std::vector<double> hprior(nh, 0.0);
  struct GT {
    int a, b;
    double post;
  };
  std::vector<GT> gts;
  std::vector<double> Lmax(nu);
  for (int i = 0; i < nu; i++) Lmax[i] = *std::max_element(L[i].begin(), L[i].end());
  // per-read haplotype weights from read-backed phasing
  std::vector<double> W(nu, 0.5);
  bool phased = false;
  if (ph.active) {
    int32_t mid = (ws + we) / 2;
    for (int i = 0; i < nu; i++) {
      W[i] = ph.weight(used[i], mid);
      if (W[i] != 0.5) phased = true;
    }
  }
  for (int a = 0; a < nh; a++)
    for (int b = a; b < nh; b++) {
      double ll = 0, llBA = 0;
      for (int i = 0; i < nu; i++) {
        double x = L[i][a], y = L[i][b];
        if (a == b && a != 0 && P.hom_cap < P.read_cap) {
          // homozygous genotypes: reads contradicting them may be mismapped/misaligned
          x = std::max(x, Lmax[i] - P.hom_cap);
          y = x;
        }
        double m = std::max(x, y);
        double px = std::pow(10.0, x - m), py = std::pow(10.0, y - m);
        ll += m + std::log10(W[i] * px + (1 - W[i]) * py);
        if (phased && a != b) llBA += m + std::log10((1 - W[i]) * px + W[i] * py);
      }
      if (phased && a != b) {
        double mx = std::max(ll, llBA);
        ll = mx + std::log10(0.5 * std::pow(10.0, ll - mx) + 0.5 * std::pow(10.0, llBA - mx));
      }
      // prior
      double pr = 0;
      std::vector<int> u = haps[a].alle;
      for (int k : haps[b].alle) u.push_back(k);
      std::sort(u.begin(), u.end());
      if (P.complex_boost != 1.0) {
        for (int hh : {a, b}) {
          if (hh == b && a == b) break;
          const auto& al = haps[hh].alle;  // sorted by position
          for (size_t q = 1; q < al.size(); q++)
            if (cl[al[q]].a.pos - cl[al[q - 1]].a.rend() <= 10) pr += std::log10(P.complex_boost);
        }
      }
      for (size_t k = 0; k < u.size(); k++) {
        bool both = (k + 1 < u.size() && u[k + 1] == u[k]);
        pr += indel_prior_log10(cl[u[k]]);
        if (both) {
          pr += std::log10(0.5);
          k++;
        }
      }
      gts.push_back({a, b, ll + pr});
    }
  std::vector<double> pv2;
  for (auto& g : gts) pv2.push_back(g.post);
  double tot = log10_sum_exp(pv2);
  int best = 0;
  for (int i = 1; i < (int)gts.size(); i++)
    if (gts[i].post > gts[best].post) best = i;
  const GT& bg = gts[best];
  bool dbg = P.debug_pos >= ws && P.debug_pos < we;
  if (dbg) {
    fprintf(stderr, "== cluster ws=%d we=%d nc=%d nh=%d nreads=%d\n", ws + 1, we, nc, nh, nu);
    for (int k = 0; k < nc; k++)
      fprintf(stderr, "  cand %d: pos=%d rlen=%d alt=%s count=%d depth=%d span=%d-%d\n", k, cl[k].a.pos + 1,
              cl[k].a.rlen, cl[k].a.alt.c_str(), cl[k].count, cl[k].depth, cl[k].span_s + 1, cl[k].span_e);
    for (int h = 0; h < nh; h++) {
      fprintf(stderr, "  hap %d:", h);
      for (int k : haps[h].alle) fprintf(stderr, " %d", k);
      fprintf(stderr, " %s\n", haps[h].seq.c_str());
    }
    for (int i = 0; i < nu; i++) {
      {
        const Read& rr = rs.reads[used[i]];
        std::string cs;
        for (uint32_t k = 0; k < rr.n_cig; k++) {
          uint32_t c = rs.cigar[rr.cig_off + k];
          cs += std::to_string(c >> 4) + "MIDNSHP=X"[c & 15];
        }
        int si = -1;
        for (int t = 0; t < nr; t++) if (seg_reads[t] == used[i]) si = t;
        std::string sq;
        for (int t = segs[si].first; t < segs[si].second; t++) sq += kBases[rs.seq[rr.seq_off + t]];
        fprintf(stderr, "  read %d pos=%d %s seg=%d-%d %s\n", i, rr.pos + 1, cs.c_str(), segs[si].first, segs[si].second, sq.c_str());
      }
      fprintf(stderr, "  read %d mq=%d:", i, rs.reads[used[i]].mapq);
      double mx = *std::max_element(L[i].begin(), L[i].end());
      for (int h = 0; h < nh; h++) fprintf(stderr, " %.2f", L[i][h] - mx);
      fprintf(stderr, "\n");
    }
    for (auto& g : gts) fprintf(stderr, "  gt %d/%d post=%.2f\n", g.a, g.b, g.post - tot);
  }
  // per-allele presence probability
  std::vector<int> copies(nc, 0);
  for (int k : haps[bg.a].alle) copies[k]++;
  for (int k : haps[bg.b].alle) copies[k]++;
  std::vector<double> absent_lp(nc);
  for (int k = 0; k < nc; k++) {
    std::vector<double> v;
    for (auto& g : gts) {
      bool has = std::find(haps[g.a].alle.begin(), haps[g.a].alle.end(), k) != haps[g.a].alle.end() ||
                 std::find(haps[g.b].alle.begin(), haps[g.b].alle.end(), k) != haps[g.b].alle.end();
      if (!has) v.push_back(g.post);
    }
    absent_lp[k] = v.empty() ? -1e9 : log10_sum_exp(v) - tot;
  }
  double gq;
  {
    std::vector<double> o;
    for (int i = 0; i < (int)gts.size(); i++)
      if (i != best) o.push_back(gts[i].post);
    gq = o.empty() ? 99 : -10.0 * (log10_sum_exp(o) - tot);
    if (gq > 99) gq = 99;
  }
  // emit: group overlapping called alleles
  std::vector<int> called;
  for (int k = 0; k < nc; k++)
    if (copies[k] > 0) called.push_back(k);
  std::sort(called.begin(), called.end(), [&](int x, int y) { return cl[x].a < cl[y].a; });
  std::vector<bool> done(nc, false);
  for (size_t i = 0; i < called.size(); i++) {
    int k = called[i];
    if (done[k]) continue;
    done[k] = true;
    std::vector<int> grp = {k};
    for (size_t j = i + 1; j < called.size(); j++) {
      int k2 = called[j];
      if (done[k2]) continue;
      bool ov = false;
      for (int g : grp) {
        const Allele& a = cl[g].a;
        const Allele& b = cl[k2].a;
        // overlap including anchor sharing
        int32_t as = a.pos - (a.is_indel() ? 1 : 0), bs = b.pos - (b.is_indel() ? 1 : 0);
        int32_t ae = std::max(a.rend(), a.pos + 1), be = std::max(b.rend(), b.pos + 1);
        if (std::max(as, bs) < std::min(ae, be)) ov = true;
      }
      if (ov) {
        grp.push_back(k2);
        done[k2] = true;
      }
    }
    double qual = -10.0 * absent_lp[k];
    for (int g : grp) qual = std::min(qual, -10.0 * absent_lp[g]);
    int dp = nu;
    if (qual < site_min_qual(dp)) continue;
    // alleles of the group carried by each haplotype of the best genotype
    std::vector<int> comboA, comboB;
    for (int g : grp) {
      if (std::find(haps[bg.a].alle.begin(), haps[bg.a].alle.end(), g) != haps[bg.a].alle.end()) comboA.push_back(g);
      if (std::find(haps[bg.b].alle.begin(), haps[bg.b].alle.end(), g) != haps[bg.b].alle.end()) comboB.push_back(g);
    }
    auto by_pos = [&](int x, int y) { return cl[x].a < cl[y].a; };
    std::sort(comboA.begin(), comboA.end(), by_pos);
    std::sort(comboB.begin(), comboB.end(), by_pos);
    if (comboA.empty() && !comboB.empty()) std::swap(comboA, comboB);
    if (comboA.empty()) continue;
    std::vector<std::vector<Allele>> combos;
    std::vector<int> gt;
    {
      std::vector<Allele> ca, cb;
      for (int g : comboA) ca.push_back(cl[g].a);
      for (int g : comboB) cb.push_back(cl[g].a);
      combos.push_back(ca);
      if (comboB.empty()) gt = {0, 1};
      else if (comboA == comboB) gt = {1, 1};
      else {
        combos.push_back(cb);
        gt = {1, 2};
      }
    }
    // skip if any allele would create an invalid record (pos 0)
    bool okr = true;
    for (auto& cmb : combos)
      for (auto& a : cmb)
        if (a.pos <= 0) okr = false;
    if (!okr) continue;
    {
      // drop combinations that reproduce the reference sequence locally
      int32_t P0 = INT32_MAX, Q0 = INT32_MIN;
      for (auto& cmb : combos)
        for (auto& a : cmb) {
          P0 = std::min(P0, a.pos);
          Q0 = std::max(Q0, a.rend());
        }
      std::vector<bool> isref(combos.size(), false);
      for (size_t ci = 0; ci < combos.size(); ci++) {
        std::string sq;
        int32_t pp = P0;
        for (auto& a : combos[ci]) {
          sq += G.ref_seq.substr(pp, a.pos - pp);
          sq += a.alt;
          pp = a.rend();
        }
        sq += G.ref_seq.substr(pp, Q0 - pp);
        isref[ci] = (sq == G.ref_seq.substr(P0, Q0 - P0));
      }
      if (combos.size() == 2 && isref[1]) {
        combos.pop_back();
        gt = {0, 1};
      }
      if (combos.size() == 2 && isref[0]) {
        combos.erase(combos.begin());
        gt = {0, 1};
      }
      if (combos.size() == 1 && isref[0]) continue;
    }
    char info[64];
    // mapping-artifact features of reads supporting the first allele vs the rest
    bool pass = true;
    char info2[200];
    {
      int ka = grp[0];
      double mq[2] = {0, 0}, pp[2] = {0, 0}, nm[2] = {0, 0};
      int n[2] = {0, 0};
      for (int i = 0; i < nu; i++) {
        double bw = -1e300, bwo = -1e300;
        for (int h = 0; h < nh; h++) {
          bool has = std::find(haps[h].alle.begin(), haps[h].alle.end(), ka) != haps[h].alle.end();
          if (has) bw = std::max(bw, L[i][h]);
          else bwo = std::max(bwo, L[i][h]);
        }
        int side;
        if (bw > bwo + 0.5) side = 1;
        else if (bwo > bw + 0.5) side = 0;
        else continue;
        const Read& rr = rs.reads[used[i]];
        n[side]++;
        mq[side] += std::min((int)rr.mapq, 60);
        pp[side] += (P.platform != PL_ILLUMINA || (rr.flag & 0x2)) ? 1 : 0;
        double burden = (double)rr.nmm - (side == 1 ? 1.0 : 0.0);
        nm[side] += std::max(0.0, burden) * 100.0 / std::max(50, rr.end - rr.pos);
      }
      int art = 0;
      if (n[0] > 0 && n[1] > 0) {
        double mqa = mq[1] / n[1], mqr = mq[0] / n[0], ppa = pp[1] / n[1], ppr = pp[0] / n[0];
        double nma = nm[1] / n[1], nmr = nm[0] / n[0];
        if (mqr - mqa > P.art_mq_diff) art++;
        if (ppr - ppa > P.art_pp_diff) art++;
        if (nma - nmr > P.art_nm_diff) art++;
        snprintf(info2, sizeof(info2), ";AD=%d,%d;MQA=%.1f;MQR=%.1f;PPA=%.2f;PPR=%.2f;NMA=%.2f;NMR=%.2f", n[0], n[1], mqa,
                 mqr, ppa, ppr, nma, nmr);
      } else {
        snprintf(info2, sizeof(info2), ";AD=%d,%d", n[0], n[1]);
      }
      if (art >= 2) pass = false;
    }
    // long homopolymer length changes are unreliable with noisy long reads
    if (P.max_hp_indel > 0) {
      for (int g : grp) {
        const Candidate& c = cl[g];
        const Allele& a = c.a;
        if (!a.is_indel()) continue;
        std::string u = (a.rlen > 0 && a.alt.empty()) ? G.ref_seq.substr(a.pos, a.rlen) : a.alt;
        if (u.empty() || (a.rlen > 0 && !a.alt.empty())) continue;
        bool hp = true;
        for (char ch : u)
          if (ch != u[0]) hp = false;
        if (hp && c.span_e - c.span_s >= P.max_hp_indel) pass = false;
      }
    }
    snprintf(info, sizeof(info), "HC=1;NH=%d", nh);
    out.push_back(make_record_combos(combos, gt, qual, (int)gq, dp, std::string(info) + info2, pass));
  }
}

void Worker::process_chunk(int32_t S, int32_t E) {
  const Params& P = G.P;
  int32_t W0 = std::max(0, S - P.margin), W1 = std::min(G.ref_len, E + P.margin);
  double t0 = now_s();
  if (!load_reads(bg, W0, W1, rs, st)) {
    fprintf(stderr, "warning: read error in chunk %d-%d\n", S, E);
  }
  double t1 = now_s();
  t_load += t1 - t0;
  std::vector<Candidate> cands;
  pileup(W0, W1, cands);
  {
    // median depth over covered positions of the chunk
    std::vector<uint32_t> d;
    d.reserve(depth.size() / 16 + 1);
    for (size_t k = 0; k < depth.size(); k += 16)
      if (depth[k] > 0) d.push_back(depth[k]);
    double med = 0;
    if (!d.empty()) {
      std::nth_element(d.begin(), d.begin() + d.size() / 2, d.end());
      med = d[d.size() / 2];
    }
    if (med > 0) chunk_depth = med;
    double q = P.min_qual_lo + (chunk_depth - P.depth_lo) * (P.min_qual - P.min_qual_lo) / (P.depth_hi - P.depth_lo);
    tl_min_qual = std::max(P.min_qual_lo, std::min(P.min_qual, q));
  }
  double t2 = now_s();
  t_pile += t2 - t1;
  // clusters: indel candidates (with repeat spans) seed clusters; SNVs near them join.
  // Build groups by sweeping candidates sorted by span start.
  struct Group {
    int32_t s, e;
    std::vector<int> idx;
    bool has_indel;
  };
  std::vector<Group> groups;
  // first, mark indel-covered zones
  std::vector<std::pair<int32_t, int32_t>> zones;
  for (auto& c : cands)
    if (c.a.is_indel()) zones.push_back({c.span_s - P.snv_join, c.span_e + P.snv_join});
  std::sort(zones.begin(), zones.end());
  std::vector<std::pair<int32_t, int32_t>> mz;
  for (auto& z : zones) {
    if (!mz.empty() && z.first <= mz.back().second) mz.back().second = std::max(mz.back().second, z.second);
    else mz.push_back(z);
  }
  // assign candidates
  size_t zi = 0;
  std::vector<int> zone_of(cands.size(), -1);
  for (size_t i = 0; i < cands.size(); i++) {
    const auto& c = cands[i];
    int32_t p = c.span_s;
    while (zi < mz.size() && mz[zi].second <= p) zi++;
    // check zone containing [span_s, span_e)
    for (size_t z = (zi > 0 ? zi - 1 : 0); z < mz.size() && mz[z].first <= c.span_e; z++) {
      if (c.span_s < mz[z].second && c.span_e > mz[z].first) {
        zone_of[i] = (int)z;
        break;
      }
    }
  }
  // units in position order: indel clusters (zones) and isolated SNV sites
  struct Unit {
    bool cluster;
    std::vector<Candidate> cands;
    int32_t key;  // first position (ownership)
    std::vector<OutRec> out;
    int marker = -1;
  };
  std::vector<Unit> units;
  {
    size_t i = 0;
    while (i < cands.size()) {
      Unit u;
      if (zone_of[i] >= 0) {
        int z = zone_of[i];
        size_t j = i;
        while (j < cands.size() && zone_of[j] == z) u.cands.push_back(cands[j++]);
        u.cluster = true;
        u.key = INT32_MAX;
        for (auto& c : u.cands) u.key = std::min(u.key, c.span_s);
        i = j;
      } else {
        int32_t p = cands[i].a.pos;
        size_t j = i;
        while (j < cands.size() && zone_of[j] < 0 && cands[j].a.is_snv() && cands[j].a.pos == p) u.cands.push_back(cands[j++]);
        if (u.cands.empty()) {
          i++;
          continue;
        }
        u.cluster = false;
        u.key = p;
        i = j;
      }
      units.push_back(std::move(u));
    }
  }
  const auto& reads = rs.reads;
  std::vector<int> active;
  size_t next_read = 0;
  auto reset_active = [&]() {
    active.clear();
    next_read = 0;
  };
  auto update_active = [&](int32_t lo, int32_t hi) {
    while (next_read < reads.size() && reads[next_read].pos < hi) {
      active.push_back((int)next_read);
      next_read++;
    }
    size_t w = 0;
    for (size_t k = 0; k < active.size(); k++)
      if (reads[active[k]].end > lo) active[w++] = active[k];
    active.resize(w);
  };
  bool do_phase = P.phasing;
  ph = Phasing();
  // pass 1: isolated SNV sites (over the whole window when phasing, for markers)
  std::vector<Marker> markers;
  for (auto& u : units) {
    if (u.cluster) continue;
    bool own = u.key >= S && u.key < E;
    if (!own && !do_phase) continue;
    update_active(u.key, u.key + 1);
    SiteCall call;
    Marker mk;
    mk.pos = u.key;
    genotype_site(rs, active, u.key, u.cands, u.out, nullptr, -1, &call, do_phase ? &mk : nullptr);
    if (!own) u.out.clear();
    double maf = call.alt_n / (double)std::max(1, call.alt_n + call.ref_n);
    bool both_strands = call.alt_rev > 0 && call.alt_rev < call.alt_n;
    if (do_phase && call.called && call.pass && call.ga == 0 && call.gb == 1 && call.gq >= P.marker_min_gq &&
        mk.obs.size() >= 4 && both_strands && maf >= 0.25 && maf <= 0.75) {
      u.marker = (int)markers.size();
      markers.push_back(std::move(mk));
    }
  }
  if (do_phase && !markers.empty()) {
    run_phasing(markers, (int)reads.size(), ph);
    if (P.verbose) {
      int nb = ph.mblock.empty() ? 0 : ph.mblock.back() + 1;
      size_t tagged = 0;
      for (auto& v : ph.rscore)
        for (auto& bs : v)
          if (std::abs(bs.second) >= 2) {
            tagged++;
            break;
          }
      fprintf(stderr, "chunk %d: markers=%zu blocks=%d reads=%zu tagged(|score|>=2)=%zu\n", S, markers.size(), nb,
              reads.size(), tagged);
    }
  }
  // pass 2: clusters (and phased re-genotyping of SNV sites)
  reset_active();
  for (auto& u : units) {
    if (u.key < S || u.key >= E) continue;
    if (u.cluster) {
      int32_t cs = INT32_MAX, ce = INT32_MIN;
      for (auto& c : u.cands) {
        cs = std::min(cs, c.span_s);
        ce = std::max(ce, c.span_e);
      }
      update_active(cs - P.flank, ce + P.flank);
      std::vector<Candidate> cl = u.cands;
      if (cl.size() > 24) {
        std::sort(cl.begin(), cl.end(), [](const Candidate& a, const Candidate& b) { return a.count > b.count; });
        cl.resize(24);
        std::sort(cl.begin(), cl.end(), [](const Candidate& a, const Candidate& b) { return a.a < b.a; });
      }
      genotype_cluster(cl, active, S, E);
    } else {
      if (ph.active) {
        update_active(u.key, u.key + 1);
        std::vector<OutRec> o2;
        genotype_site(rs, active, u.key, u.cands, o2, &ph, u.marker);
        u.out.swap(o2);
      }
      for (auto& r : u.out) out.push_back(std::move(r));
    }
  }
  t_geno += now_s() - t2;
}

// Build the 16 kb linear index of the target contig by scanning the BAM once
// (fallback when no usable BAI is present).
static void build_linear_index() {
  BgzfReader bg;
  if (!bg.open(G.bam_path) || !bg.seek(G.hdr.data_voff)) return;
  std::vector<uint8_t> rec;
  std::vector<uint64_t> lin((size_t)(G.ref_len >> 14) + 2, 0);
  for (;;) {
    uint64_t v = bg.tell();
    int32_t bs;
    if (!bg.read(&bs, 4) || bs < 32) break;
    rec.resize((size_t)bs);
    if (!bg.read(rec.data(), (size_t)bs)) break;
    int32_t refid, pos;
    memcpy(&refid, &rec[0], 4);
    memcpy(&pos, &rec[4], 4);
    if (refid != G.refid) {
      if (refid < 0 || refid > G.refid) break;
      continue;
    }
    uint16_t n_cig;
    memcpy(&n_cig, &rec[12], 2);
    uint8_t l_rn = rec[8];
    int32_t end = pos;
    size_t co = 32 + l_rn;
    for (int k = 0; k < n_cig && co + 4 * (size_t)k + 4 <= rec.size(); k++) {
      uint32_t c;
      memcpy(&c, &rec[co + 4 * (size_t)k], 4);
      if (op_ref(c & 0xf)) end += (int32_t)(c >> 4);
    }
    if (n_cig == 2) end = std::max(end, pos + 1000000);  // possible CG-tag CIGAR: be generous
    if (end <= pos) end = pos + 1;
    if (pos < 0) continue;
    size_t w0 = (size_t)pos >> 14, w1 = (size_t)(end - 1) >> 14;
    if (w1 >= lin.size()) w1 = lin.size() - 1;
    for (size_t w = w0; w <= w1 && w < lin.size(); w++)
      if (lin[w] == 0) lin[w] = v;
  }
  // windows without reads inherit the previous offset
  uint64_t last = G.hdr.data_voff;
  for (auto& x : lin) {
    if (x == 0) x = last;
    else last = x;
  }
  G.lin = lin;
}

// ------------------------------------------------------------------ self-calibration
// Per-read indel error rates inside homopolymers / STRs are measured on a
// sample of chunks: for every reference repeat tract spanned by a read (5 bp
// of aligned flank on both sides, MAPQ >= 20) we record whether the read has an
// indel touching the tract. Per (period, units) bin a 3-component binomial
// mixture (sequencing error / het / hom variant) is fitted by EM, so real
// variant loci do not inflate the error estimate.
struct TractLocus {
  int32_t s, e;
  int8_t period;
  int8_t units;
  int n = 0, x = 0, xd = 0;
};

static void find_tracts(int32_t S, int32_t E, std::vector<TractLocus>& out) {
  const std::string& ref = G.ref_seq;
  out.clear();
  for (int k = 1; k <= 4; k++) {
    int32_t i = S;
    while (i + k <= E) {
      int32_t j = i + k;
      while (j < E && ref[j] == ref[j - k]) j++;
      int len = j - i, copies = len / k;
      bool valid = (k == 1) ? len >= 2 : (copies >= 2 && len >= 2 * k + (k <= 2 ? 1 : 0));
      if (valid) {
        for (int t = 0; t < k && valid; t++)
          if (ref[i + t] == 'N') valid = false;
      }
      if (valid && k > 1) {
        bool homo = true;
        for (int t = 1; t < k; t++)
          if (ref[i + t] != ref[i]) homo = false;
        if (homo) valid = false;
        for (int d = 1; d < k && valid; d++) {
          if (k % d) continue;
          bool per = true;
          for (int t = d; t < k; t++)
            if (ref[i + t] != ref[i + t - d]) per = false;
          if (per) valid = false;
        }
      }
      if (valid) {
        TractLocus t;
        t.s = i;
        t.e = j;
        t.period = (int8_t)k;
        t.units = (int8_t)std::min(k == 1 ? len : copies, k == 1 ? 30 : 15);
        out.push_back(t);
        i = (k == 1) ? j : j - k + 1;
      } else {
        i++;
      }
    }
  }
  std::sort(out.begin(), out.end(), [](const TractLocus& a, const TractLocus& b) { return a.s < b.s; });
}

static void tract_counts(const ReadSet& rs, std::vector<TractLocus>& tr) {
  std::vector<std::pair<int32_t, int32_t>> ev;  // indel events: [s, e) ; insertion: s == e
  std::vector<char> evdel;
  for (const Read& r : rs.reads) {
    if (r.mapq < 20) continue;
    ev.clear();
    evdel.clear();
    int32_t rp = r.pos;
    const uint32_t* c = &rs.cigar[r.cig_off];
    for (uint32_t k = 0; k < r.n_cig; k++) {
      int op = c[k] & 0xf;
      int32_t l = (int32_t)(c[k] >> 4);
      if (op == C_I) {
        ev.push_back({rp, rp});
        evdel.push_back(0);
      } else if (op == C_D) {
        ev.push_back({rp, rp + l});
        evdel.push_back(1);
      }
      if (op_ref(op)) rp += l;
    }
    int32_t lo = r.pos + 5, hi = r.end - 5;
    if (hi <= lo) continue;
    size_t t = std::lower_bound(tr.begin(), tr.end(), lo, [](const TractLocus& a, int32_t v) { return a.s < v; }) -
               tr.begin();
    for (; t < tr.size() && tr[t].s < hi; t++) {
      TractLocus& L = tr[t];
      if (L.e > hi) continue;
      L.n++;
      int hit = 0, hd = 0;
      // events are in reference order; deletions are <= max_indel_len long in practice
      size_t q0 = std::lower_bound(ev.begin(), ev.end(), std::make_pair(L.s - 1 - 2000, INT32_MIN)) - ev.begin();
      for (size_t q = q0; q < ev.size() && ev[q].first <= L.e; q++) {
        bool touch = evdel[q] ? (ev[q].first < L.e + 1 && ev[q].second > L.s - 1) : (ev[q].first >= L.s && ev[q].first <= L.e);
        if (touch) {
          hit = 1;
          if (evdel[q]) hd = 1;
        }
      }
      L.x += hit;
      L.xd += hd;
    }
  }
}

static void calibrate(int32_t rstart, int32_t rend, int nthreads) {
  const Params& P = G.P;
  double t_cal0 = now_s();
  // all chunks, visited in a spread-out order (bit-reversal permutation) until
  // 16 chunks with data have been measured
  const int32_t csz = 1000000;
  std::vector<std::pair<int32_t, int32_t>> all;
  for (int32_t s0 = rstart; s0 < rend; s0 += csz) all.push_back({s0, std::min(rend, s0 + csz)});
  int nb = 1;
  while ((1 << nb) < (int)all.size()) nb++;
  std::vector<std::pair<int32_t, int32_t>> cks;
  for (int i = 0; i < (1 << nb); i++) {
    int r = 0;
    for (int b = 0; b < nb; b++)
      if (i & (1 << b)) r |= 1 << (nb - 1 - b);
    if (r < (int)all.size()) cks.push_back(all[r]);
  }
  std::vector<std::vector<TractLocus>> res(cks.size());
  std::atomic<size_t> next{0};
  std::atomic<int> good{0};
  std::vector<char> isgood(cks.size(), 0);
  std::vector<std::thread> th;
  for (int t = 0; t < std::min<int>(nthreads, (int)cks.size()); t++) {
    th.emplace_back([&]() {
      BgzfReader bg;
      if (!bg.open(G.bam_path)) return;
      ReadSet rs;
      LoadStats st;
      for (;;) {
        if (good.load() >= 16) break;
        size_t k = next.fetch_add(1);
        if (k >= cks.size()) break;
        if (!load_reads(bg, cks[k].first, cks[k].second, rs, st)) continue;
        if (rs.reads.size() < 200) continue;
        good++;
        isgood[k] = 1;
        std::vector<TractLocus> tr;
        find_tracts(cks[k].first, cks[k].second, tr);
        tract_counts(rs, tr);
        res[k] = std::move(tr);
      }
    });
  }
  for (auto& x : th) x.join();
  // deterministic selection: the first 16 chunks with data in visiting order
  {
    int kept = 0;
    for (size_t k = 0; k < cks.size(); k++) {
      if (!isgood[k]) continue;
      if (kept >= 16) res[k].clear();
      else kept++;
    }
  }
  if (P.verbose) fprintf(stderr, "calibration pass: %.1fs\n", now_s() - t_cal0);
  // EM per bin
  int nbins_ok = 0;
  double dsum = 0, xsum = 0;
  for (int k = 1; k <= 4; k++) {
    int umax = k == 1 ? 30 : 15;
    std::vector<double> est(umax + 1, -100.0), wts(umax + 1, 0);
    for (int u = 2; u <= umax; u++) {
      std::vector<const TractLocus*> loci;
      for (auto& v : res)
        for (auto& L : v)
          if (L.period == k && L.units == u && L.n >= 6) loci.push_back(&L);
      if (loci.size() < 25) continue;
      double sx = 0, sn = 0;
      for (auto* L : loci) {
        sx += L->x;
        sn += L->n;
      }
      double e = std::min(0.4, std::max(1e-5, sx / sn * 0.5));
      double w0 = 0.85, w1 = 0.1, w2 = 0.05;
      std::vector<double> r0(loci.size());
      for (int it = 0; it < 60; it++) {
        double p0 = e, p1 = 0.5 + 0.5 * e, p2 = std::max(0.6, 1.0 - e);
        double a0 = 0, a1 = 0, a2 = 0, nx = 0, nn = 0;
        for (size_t i = 0; i < loci.size(); i++) {
          double x = loci[i]->x, n = loci[i]->n;
          double l0 = std::log(w0) + x * std::log(p0) + (n - x) * std::log(1 - p0);
          double l1 = std::log(w1) + x * std::log(p1) + (n - x) * std::log(1 - p1);
          double l2 = std::log(w2) + x * std::log(p2) + (n - x) * std::log(std::max(1e-9, 1 - p2));
          double m = std::max(l0, std::max(l1, l2));
          double q0 = std::exp(l0 - m), q1 = std::exp(l1 - m), q2 = std::exp(l2 - m), z = q0 + q1 + q2;
          q0 /= z;
          q1 /= z;
          q2 /= z;
          r0[i] = q0;
          a0 += q0;
          a1 += q1;
          a2 += q2;
          nx += q0 * x;
          nn += q0 * n;
        }
        double tot = a0 + a1 + a2;
        w0 = std::max(1e-3, a0 / tot);
        w1 = std::max(1e-3, a1 / tot);
        w2 = std::max(1e-3, a2 / tot);
        e = std::min(0.45, std::max(1e-6, (nx + 0.5) / (nn + 1.0)));
      }
      est[u] = std::log10(e);
      wts[u] = (double)loci.size();
      if (getenv("VC_DEBUG_CALIB"))
        fprintf(stderr, "calib k=%d u=%d loci=%zu pooled=%.4f e=%.5f w=%.2f/%.2f/%.2f\n", k, u, loci.size(), sx / sn, e, w0,
                w1, w2);
      if (k == 1 && u >= 6) {
        for (size_t i = 0; i < loci.size(); i++) {
          dsum += r0[i] * loci[i]->xd;
          xsum += r0[i] * loci[i]->x;
        }
      }
    }
    // weighted log-linear fit for extrapolation; monotone non-decreasing table
    double sw = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
    int npts = 0;
    for (int u = 2; u <= umax; u++)
      if (est[u] > -99 && wts[u] > 0) {
        double w = std::sqrt(wts[u]);
        sw += w;
        sx += w * u;
        sy += w * est[u];
        sxx += w * u * u;
        sxy += w * u * est[u];
        npts++;
      }
    bool fit = npts >= 3 && (sw * sxx - sx * sx) > 1e-9;
    double b = fit ? (sw * sxy - sx * sy) / (sw * sxx - sx * sx) : 0, a = fit ? (sy - b * sx) / sw : 0;
    if (fit && b < 0) b = 0;
    double run = -10;
    for (int u = 2; u <= umax; u++) {
      double v;
      if (est[u] > -99) v = est[u];
      else if (fit) v = a + b * u;
      else continue;
      v = std::min(-0.3, std::max(v, run));
      run = v;
      G.calib_has[k][u] = true;
      G.calib_l10[k][u] = v;
      nbins_ok++;
    }
  }
  if (xsum > 50) G.calib_delfrac = std::min(0.85, std::max(0.3, dsum / xsum));
  G.calib_ok = nbins_ok > 0;
  if (P.verbose) {
    fprintf(stderr, "calibration: bins=%d delfrac=%.2f\n", nbins_ok, G.calib_delfrac);
    for (int k = 1; k <= 2; k++) {
      fprintf(stderr, "  period %d:", k);
      for (int u = 2; u <= (k == 1 ? 20 : 10); u++)
        if (G.calib_has[k][u]) fprintf(stderr, " %d:%.2f", u, G.calib_l10[k][u]);
      fprintf(stderr, "\n");
    }
  }
}

static double site_min_qual(int dp) {
  const Params& P = G.P;
  if (!P.local_qual) return tl_min_qual;
  double q = P.min_qual_lo + (dp - P.depth_lo) * (P.min_qual - P.min_qual_lo) / (P.depth_hi - P.depth_lo);
  q = std::max(P.min_qual_lo, std::min(P.min_qual, q));
  return std::min(tl_min_qual, q);
}

// ------------------------------------------------------------------ main
static void usage() { fprintf(stderr, "usage: vc <reads.bam> <ref.fa> <out.vcf> <threads>\n"); }

int main(int argc, char** argv) {
  if (argc < 5) {
    usage();
    return 1;
  }
  double T0 = now_s();
  G.bam_path = argv[1];
  std::string ref_path = argv[2];
  std::string out_path = argv[3];
  G.P.threads = std::max(1, atoi(argv[4]));
  const char* region_env = getenv("VC_REGION");
  if (getenv("VC_VERBOSE")) G.P.verbose = true;
  if (getenv("VC_SUBSAMPLE")) G.subsample = atof(getenv("VC_SUBSAMPLE"));
  if (getenv("VC_DEBUG")) G.P.debug_pos = atoi(getenv("VC_DEBUG")) - 1;

  BgzfReader hb;
  if (!hb.open(G.bam_path)) {
    fprintf(stderr, "cannot open %s\n", G.bam_path.c_str());
    return 1;
  }
  if (!read_bam_header(hb, G.hdr)) {
    fprintf(stderr, "cannot parse BAM header\n");
    return 1;
  }
  std::string pl = G.hdr.platform;
  if (pl.find("PACBIO") != std::string::npos || pl == "PB" || pl.find("HIFI") != std::string::npos)
    G.P.platform = PL_HIFI;
  else if (pl.find("ONT") != std::string::npos || pl.find("NANOPORE") != std::string::npos)
    G.P.platform = PL_ONT;
  else
    G.P.platform = PL_ILLUMINA;
  Params& P = G.P;
  if (P.platform != PL_ILLUMINA) {
    P.clip_candidates = false;
    P.phasing = true;
    P.fuzzy_indels = true;
  }
  if (P.platform == PL_HIFI) {
    P.use_supplementary = false;
    P.min_mapq = 1;
    P.snv_min_af = 0.12;
    P.indel_min_af = 0.12;
    P.gcp = 0.2;
    P.geno_min_bq = 10;
    P.edge_mask = 15;
    P.geno_edge_mask = 15;
    P.margin = 20000;
    P.read_cap = 3.0;
    P.max_starts_per_kb = 250;
    P.max_cluster_span = 600;
    P.hp_del_frac = 0.6;
    P.repeat_prior_frac = 0.1;
    P.err_floor_ref = 0.001;
    P.max_hp_indel = 22;
  } else if (P.platform == PL_ONT) {
    P.use_supplementary = false;
    P.min_mapq = 1;
    P.snv_min_af = 0.15;
    P.indel_min_af = 0.2;
    P.gcp = 0.3;
    P.min_bq = 8;
    P.geno_min_bq = 8;
    P.edge_mask = 25;
    P.geno_edge_mask = 25;
    P.margin = 20000;
    P.read_cap = 3.0;
    P.max_starts_per_kb = 250;
    P.max_cluster_span = 600;
    P.het_indel = 1e-4;
    P.hp_del_frac = 0.7;
    P.repeat_prior_frac = 0.03;
    P.err_floor_ref = 0.005;
    P.max_hp_indel = 16;
  }
  if (const char* ov = getenv("VC_PARAMS")) {
    std::string all = ov;
    size_t p0 = 0;
    while (p0 < all.size()) {
      size_t e = all.find(',', p0);
      if (e == std::string::npos) e = all.size();
      std::string kv = all.substr(p0, e - p0);
      p0 = e + 1;
      size_t eq = kv.find('=');
      if (eq == std::string::npos) continue;
      std::string k = kv.substr(0, eq);
      double v = atof(kv.c_str() + eq + 1);
      if (k == "min_bq") P.min_bq = (int)v;
      else if (k == "geno_min_bq") P.geno_min_bq = (int)v;
      else if (k == "err_floor") P.err_floor = v;
      else if (k == "err_floor_ref") P.err_floor_ref = v;
      else if (k == "phasing") P.phasing = v != 0;
      else if (k == "read_cap") P.read_cap = v;
      else if (k == "complex_boost") P.complex_boost = v;
      else if (k == "hom_cap") P.hom_cap = v;
      else if (k == "max_sor") P.max_sor = v;
      else if (k == "art_mq_diff") P.art_mq_diff = v;
      else if (k == "sb_sor") P.sb_sor = v;
      else if (k == "lr_max_sor") P.lr_max_sor = v;
      else if (k == "polyg_filter") P.polyg_filter = v != 0;
      else if (k == "geno_edge_mask") P.geno_edge_mask = (int)v;
      else if (k == "geno_edge_min_clip") P.geno_edge_min_clip = (int)v;
      else if (k == "sb_bqa") P.sb_bqa = v;
      else if (k == "art_pp_diff") P.art_pp_diff = v;
      else if (k == "art_nm_diff") P.art_nm_diff = v;
      else if (k == "para_nm_diff") P.para_nm_diff = v;
      else if (k == "para_max_af") P.para_max_af = v;
      else if (k == "min_qual") P.min_qual = v;
      else if (k == "min_qual_lo") P.min_qual_lo = v;
      else if (k == "local_qual") P.local_qual = v != 0;
      else if (k == "snv_min_af") P.snv_min_af = v;
      else if (k == "indel_min_af") P.indel_min_af = v;
      else if (k == "het_snv") P.het_snv = v;
      else if (k == "titv_prior") P.titv_prior = v != 0;
      else if (k == "cpg_mult") P.cpg_mult = v;
      else if (k == "het_indel") P.het_indel = v;
      else if (k == "repeat_prior") P.repeat_prior = v != 0;
      else if (k == "repeat_prior_frac") P.repeat_prior_frac = v;
      else if (k == "gcp") P.gcp = v;
      else if (k == "str_gcp") P.str_gcp = v;
      else if (k == "flank") P.flank = (int)v;
      else if (k == "snv_join") P.snv_join = (int)v;
      else if (k == "min_mapq") P.min_mapq = (int)v;
      else if (k == "mq0_as") P.mq0_as = (int)v;
      else if (k == "min_alt_count") P.min_alt_count = (int)v;
      else if (k == "chunk_size") P.chunk_size = (int)v;
      else if (k == "fuzzy_indels") P.fuzzy_indels = v != 0;
      else if (k == "calibrate") P.calibrate = v != 0;
      else if (k == "calibrate_illumina_str") P.calibrate_illumina_str = v != 0;
      else if (k == "max_hp_indel") P.max_hp_indel = (int)v;
      else if (k == "margin") P.margin = (int)v;
      else if (k == "edge_mask") P.edge_mask = (int)v;
      else if (k == "hp_del_frac") P.hp_del_frac = v;
      else if (k == "clip_candidates") P.clip_candidates = v != 0;
      else if (k == "min_clip") P.min_clip = (int)v;
      else if (k == "max_cigar_indel") P.max_cigar_indel = (int)v;
      else if (k == "use_supplementary") P.use_supplementary = v != 0;
      else fprintf(stderr, "unknown param %s\n", k.c_str());
    }
  }
  // contig
  G.refid = -1;
  for (size_t i = 0; i < G.hdr.names.size(); i++)
    if (G.hdr.names[i] == "chr20") G.refid = (int)i;
  if (G.refid < 0)
    for (size_t i = 0; i < G.hdr.names.size(); i++)
      if (G.hdr.names[i] == "20") G.refid = (int)i;
  std::string got;
  if (!load_reference(ref_path, "chr20", G.ref_seq, got)) {
    fprintf(stderr, "cannot load reference\n");
    return 1;
  }
  G.ref_len = (int32_t)G.ref_seq.size();
  G.ref_code.resize(G.ref_len);
  for (int32_t i = 0; i < G.ref_len; i++) G.ref_code[i] = base_code(G.ref_seq[i]);
  if (!read_bai_linear(G.bam_path + ".bai", G.refid, G.lin)) {
    std::string alt = G.bam_path;
    if (alt.size() > 4 && alt.substr(alt.size() - 4) == ".bam") alt = alt.substr(0, alt.size() - 4) + ".bai";
    if (!read_bai_linear(alt, G.refid, G.lin)) {
      fprintf(stderr, "warning: no usable BAI index; building a linear index by scanning the BAM\n");
      G.lin.clear();
      if (G.refid >= 0) build_linear_index();
    }
  }
  int32_t rstart = 0, rend = G.ref_len;
  if (region_env) {
    int a, b;
    if (sscanf(region_env, "%d-%d", &a, &b) == 2) {
      rstart = std::max(0, a);
      rend = std::min(G.ref_len, b);
    }
  }
  if (P.verbose)
    fprintf(stderr, "platform=%s (%d) refid=%d ref_len=%d lin=%zu setup=%.2fs\n", pl.c_str(), (int)P.platform,
            G.refid, G.ref_len, G.lin.size(), now_s() - T0);
  if (G.refid >= 0 && P.calibrate && (P.platform != PL_ILLUMINA || P.calibrate_illumina_str))
    calibrate(rstart, rend, P.threads);
  std::vector<std::pair<int32_t, int32_t>> chunks;
  if (G.refid >= 0) {
    // skip leading/trailing regions without index data quickly: just chunk everything
    for (int32_t s = rstart; s < rend; s += P.chunk_size) chunks.push_back({s, std::min(rend, s + P.chunk_size)});
  }
  std::vector<std::vector<OutRec>> results(chunks.size());
  std::atomic<size_t> next{0};
  std::vector<std::thread> th;
  std::mutex mu;
  double t_load = 0, t_pile = 0, t_geno = 0;
  uint64_t n_hmm = 0, n_cl = 0, n_rec = 0, n_kept = 0, hmm_cells_total = 0;
  int nthreads = std::min<int>(P.threads, std::max<size_t>(1, chunks.size()));
  for (int t = 0; t < nthreads; t++) {
    th.emplace_back([&]() {
      Worker w;
      if (!w.bg.open(G.bam_path)) return;
      for (;;) {
        size_t k = next.fetch_add(1);
        if (k >= chunks.size()) break;
        w.out.clear();
        w.process_chunk(chunks[k].first, chunks[k].second);
        results[k] = std::move(w.out);
        w.out = std::vector<OutRec>();
      }
      std::lock_guard<std::mutex> lk(mu);
      t_load += w.t_load;
      t_pile += w.t_pile;
      t_geno += w.t_geno;
      n_hmm += w.n_hmm;
      hmm_cells_total += w.hmm_cells;
      n_cl += w.n_clusters;
      n_rec += w.st.n_records;
      n_kept += w.st.n_kept;
    });
  }
  for (auto& x : th) x.join();
  // write VCF
  std::vector<OutRec> all;
  for (auto& v : results)
    for (auto& r : v) all.push_back(std::move(r));
  std::stable_sort(all.begin(), all.end(), [](const OutRec& a, const OutRec& b) { return a.pos < b.pos; });
  FILE* fo = fopen(out_path.c_str(), "w");
  if (!fo) {
    fprintf(stderr, "cannot write %s\n", out_path.c_str());
    return 1;
  }
  fprintf(fo, "##fileformat=VCFv4.2\n");
  fprintf(fo, "##source=vc-hapcaller\n");
  fprintf(fo, "##contig=<ID=chr20,length=%d>\n", G.ref_len);
  fprintf(fo, "##FILTER=<ID=PASS,Description=\"All filters passed\">\n");
  fprintf(fo, "##FILTER=<ID=LowQual,Description=\"Low quality\">\n");
  fprintf(fo, "##INFO=<ID=AD,Number=.,Type=Integer,Description=\"Allele depths\">\n");
  fprintf(fo, "##INFO=<ID=HC,Number=0,Type=Flag,Description=\"Genotyped by haplotype realignment\">\n");
  fprintf(fo, "##INFO=<ID=NH,Number=1,Type=Integer,Description=\"Number of candidate haplotypes\">\n");
  fprintf(fo, "##INFO=<ID=SOR,Number=1,Type=Float,Description=\"Strand odds ratio\">\n");
  fprintf(fo, "##INFO=<ID=MQA,Number=1,Type=Float,Description=\"Mean MAPQ of alt-supporting reads\">\n");
  fprintf(fo, "##INFO=<ID=MQR,Number=1,Type=Float,Description=\"Mean MAPQ of ref-supporting reads\">\n");
  fprintf(fo, "##INFO=<ID=PPA,Number=1,Type=Float,Description=\"Proper-pair fraction of alt-supporting reads\">\n");
  fprintf(fo, "##INFO=<ID=PPR,Number=1,Type=Float,Description=\"Proper-pair fraction of ref-supporting reads\">\n");
  fprintf(fo, "##INFO=<ID=NMA,Number=1,Type=Float,Description=\"Mismatch burden per 100bp of alt-supporting reads\">\n");
  fprintf(fo, "##INFO=<ID=NMR,Number=1,Type=Float,Description=\"Mismatch burden per 100bp of ref-supporting reads\">\n");
  fprintf(fo, "##INFO=<ID=BQA,Number=1,Type=Float,Description=\"Mean base quality of alt-supporting bases\">\n");
  fprintf(fo, "##INFO=<ID=BQR,Number=1,Type=Float,Description=\"Mean base quality of ref-supporting bases\">\n");
  fprintf(fo, "##INFO=<ID=PH,Number=0,Type=Flag,Description=\"Genotyped with read-backed phasing\">\n");
  fprintf(fo, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
  fprintf(fo, "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n");
  fprintf(fo, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n");
  fprintf(fo, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n");
  std::string prev;
  int written = 0;
  for (auto& r : all) {
    if (r.line == prev) continue;
    fputs(r.line.c_str(), fo);
    fputc('\n', fo);
    prev = r.line;
    written++;
  }
  if (written == 0) {
    // the contract requires at least one record: emit a non-variant placeholder
    int32_t p = 0;
    while (p < G.ref_len && base_code(G.ref_seq[p]) > 3) p++;
    if (p >= G.ref_len) p = 0;
    fprintf(fo, "chr20\t%d\t.\t%c\t.\t0\tLowQual\t.\tGT\t0/0\n", p + 1, G.ref_seq.empty() ? 'N' : G.ref_seq[p]);
  }
  fclose(fo);
  if (P.verbose)
    fprintf(stderr,
            "records read=%llu kept=%llu clusters=%llu hmm=%llu cells=%.2fG written=%d; thread-sum load=%.1fs pile=%.1fs "
            "geno=%.1fs; wall=%.1fs\n",
            (unsigned long long)n_rec, (unsigned long long)n_kept, (unsigned long long)n_cl,
            (unsigned long long)n_hmm, hmm_cells_total / 1e9, written, t_load, t_pile, t_geno, now_s() - T0);
  return 0;
}
