// Shared types for the variant caller.
#pragma once
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

enum Platform { PL_ILLUMINA = 0, PL_HIFI = 1, PL_ONT = 2 };

enum CigOp { C_M = 0, C_I = 1, C_D = 2, C_N = 3, C_S = 4, C_H = 5, C_P = 6, C_EQ = 7, C_X = 8 };

static inline bool op_ref(int op) { return op == C_M || op == C_D || op == C_N || op == C_EQ || op == C_X; }
static inline bool op_query(int op) { return op == C_M || op == C_I || op == C_S || op == C_EQ || op == C_X; }

struct Read {
  int32_t pos = 0, end = 0;  // aligned reference span [pos, end)
  uint32_t cig_off = 0, n_cig = 0;
  uint64_t seq_off = 0;
  int32_t len = 0;
  uint16_t flag = 0;
  uint8_t mapq = 0;
  uint8_t pad = 0;
  uint16_t nmm = 0;  // high-quality mismatches vs reference over the aligned part
  uint64_t name_hash = 0;
  bool reverse() const { return flag & 0x10; }
};

struct ReadSet {
  std::vector<Read> reads;
  std::vector<uint32_t> cigar;
  std::vector<uint8_t> seq;   // 0..3 = ACGT, 4 = N
  std::vector<uint8_t> qual;  // phred
  void clear() {
    reads.clear();
    cigar.clear();
    seq.clear();
    qual.clear();
  }
};

// A variant allele as a replacement of ref[pos, pos+rlen) by alt.
// SNV: rlen 1, alt 1 base. Deletion: rlen L, alt "". Insertion: rlen 0, alt seq (inserted before pos).
struct Allele {
  int32_t pos = 0;
  int32_t rlen = 0;
  std::string alt;
  bool is_snv() const { return rlen == 1 && alt.size() == 1; }
  bool is_indel() const { return (int)alt.size() != rlen; }
  int32_t rend() const { return pos + rlen; }
  bool operator==(const Allele& o) const { return pos == o.pos && rlen == o.rlen && alt == o.alt; }
  bool operator<(const Allele& o) const {
    if (pos != o.pos) return pos < o.pos;
    if (rlen != o.rlen) return rlen < o.rlen;
    return alt < o.alt;
  }
};

static inline bool alleles_conflict(const Allele& a, const Allele& b) {
  // two alleles cannot be on the same haplotype if their ref spans overlap
  int32_t s = std::max(a.pos, b.pos), e = std::min(a.rend(), b.rend());
  if (s < e) return true;
  if (a.rlen == 0 && b.rlen == 0 && a.pos == b.pos) return true;
  if (a.rlen == 0 && a.pos > b.pos && a.pos < b.rend()) return true;
  if (b.rlen == 0 && b.pos > a.pos && b.pos < a.rend()) return true;
  // insertion at the start of a deletion/SNV is fine (inserted before)
  return false;
}

static const char kBases[] = "ACGTN";
