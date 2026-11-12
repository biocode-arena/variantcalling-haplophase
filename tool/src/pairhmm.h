// Pair-HMM (forward algorithm) for read-vs-haplotype likelihoods.
// The read segment is aligned globally, the haplotype locally (free start/end).
#pragma once
#include <cmath>
#include <cstdint>
#include <vector>

struct PairHMM {
  std::vector<double> Mp, Ip, Dp, Mc, Ic, Dc;
  // match/mismatch emission tables per quality
  double em_match[128], em_mis[128];
  PairHMM() {
    for (int q = 0; q < 128; q++) {
      double e = std::pow(10.0, -q / 10.0);
      if (e > 0.75) e = 0.75;
      em_match[q] = 1.0 - e;
      em_mis[q] = e / 3.0;
    }
  }

  // x: read bases (0..4), q: phred quals, n: length.
  // y: haplotype bases, m: length.
  // gop[j]: gap open probability for gaps starting after hap position j (size m)
  // gcp: gap continuation probability.
  // Returns log10 P(x | y).
  // gcp[j]: gap continuation probability at hap position j. mm: match->match transition (constant).
  double log10_prob(const uint8_t* x, const uint8_t* q, int n, const uint8_t* y, int m, const double* gopI,
                    const double* gopD, const double* gcp, double mm) {
    if (n == 0) return 0.0;
    if ((int)Mp.size() < m + 1) {
      Mp.resize(m + 1);
      Ip.resize(m + 1);
      Dp.resize(m + 1);
      Mc.resize(m + 1);
      Ic.resize(m + 1);
      Dc.resize(m + 1);
    }
    double log_scale = 0.0;
    // row 0: deletion state carries uniform start
    double init = 1.0 / m;
    for (int j = 0; j <= m; j++) {
      Mp[j] = 0.0;
      Ip[j] = 0.0;
      Dp[j] = init;
    }
    // Dp[0] is the virtual start before hap position 0
    for (int i = 1; i <= n; i++) {
      uint8_t xb = x[i - 1];
      int qq = q[i - 1];
      if (qq > 127) qq = 127;
      double pm = em_match[qq], px = em_mis[qq];
      Mc[0] = 0.0;
      Ic[0] = 0.0;
      Dc[0] = 0.0;
      double rowmax = 0.0;
      for (int j = 1; j <= m; j++) {
        // gap parameters indexed by the haplotype position adjacent to the gap
        double goI = gopI[j - 1], goD = gopD[j - 1], gc = gcp[j - 1];
        double gcm = (j >= 2) ? gcp[j - 2] : gc;
        double em = (xb == y[j - 1] || xb == 4 || y[j - 1] == 4) ? pm : px;
        double fromM = Mp[j - 1] * mm;
        double fromI = Ip[j - 1] * (1.0 - gcm);
        double fromD = (i == 1) ? Dp[j - 1] : Dp[j - 1] * (1.0 - gcm);
        double M = em * (fromM + fromI + fromD);
        double I = Mp[j] * goI + Ip[j] * gc;
        double D = Mc[j - 1] * goD + Dc[j - 1] * gc;
        Mc[j] = M;
        Ic[j] = I;
        Dc[j] = D;
        double s = M + I;
        if (s > rowmax) rowmax = s;
      }
      if (rowmax < 1e-250 && rowmax > 0) {
        double sc = 1.0 / rowmax;
        for (int j = 0; j <= m; j++) {
          Mc[j] *= sc;
          Ic[j] *= sc;
          Dc[j] *= sc;
        }
        log_scale += std::log10(rowmax);
      }
      std::swap(Mp, Mc);
      std::swap(Ip, Ic);
      std::swap(Dp, Dc);
    }
    double tot = 0.0;
    for (int j = 1; j <= m; j++) tot += Mp[j] + Ip[j];
    if (tot <= 0) return -1000.0 + log_scale;
    return std::log10(tot) + log_scale;
  }
};
