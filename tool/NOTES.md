# vc — germline small-variant caller (C++17, CPU only, no GPU code)

Entry point: `variantcaller/run.sh <reads.bam> <ref.fa> <out.vcf> <threads>`.
`build.sh` compiles `src/main.cpp` (headers `src/inflate.h`, `src/bam.h`,
`src/pairhmm.h`, `src/common.h`) with `g++ -O3 -std=c++17 -pthread` into
`bin/vc` (about 7 s); `run.sh` runs the build itself if the binary is missing,
and if the caller ever exits abnormally it retries once with the optional
stages (phasing, self-calibration, clip/fuzzy candidates) disabled.
No external libraries: C++ standard library and POSIX only.

## Input handling

* **BAM decoding**: own raw-DEFLATE decoder (`src/inflate.h`, written from
  RFC 1951 — zlib headers are not available) and BGZF/BAM/BAI parser
  (`src/bam.h`, from the SAM/BAM specification). CIGARs with more than 65535
  operations are read from the `CG:B,I` tag; `=`/`X`/`N`/`P`/`H` operations
  are supported. Missing base qualities get a platform default (Q20 Illumina,
  Q30 HiFi, Q15 ONT).
* **Platform**: first `@RG` line carrying `PL`: `PACBIO` -> HiFi, `ONT` ->
  Nanopore, anything else / no `PL` -> Illumina. Parameters switch per
  platform (table below).
* **Parallelism**: chr20 is cut into 1 Mb chunks handled by a pool of
  `<threads>` workers. Each worker seeks with the BAI linear index and decodes
  its own BGZF blocks, loading the reads that overlap the chunk plus a margin
  (1 kb Illumina, 20 kb long reads so that phasing sees markers on both sides
  of a chunk boundary). Output records of all chunks are merged and sorted.
  Without a usable BAI a linear index is built by one sequential scan. Output
  is identical for any thread count / chunk size (checked).
* **Read filters**: unmapped, secondary, QC-fail, duplicate and supplementary
  records are dropped; MAPQ 0 is dropped; other MAPQs are used as
  probabilities. Overlapping mates of a pair are counted once. Reads whose
  base qualities are degenerate (mean < Q3) get the platform default. A depth
  guard keeps at most 1650 (Illumina, ~250x) / 250 (long reads) read starts per 1 kb
  (extreme pileups in satellites; not in any benchmark truth).

## Algorithm

0. **Self-calibration (HiFi, ONT)**. Before calling, up to 16 chunks with
   data (visited in a fixed spread-out order) are scanned: for every reference
   homopolymer / STR tract (period 1-4) spanned by a read with MAPQ >= 20 and
   5 bp of aligned flank, we record whether the read has an indel touching
   the tract. Per (period, length) bin a three-component binomial mixture
   (sequencing error / het / hom variant) is fitted by EM, so real variant loci
   do not inflate the estimate; bins without enough loci are extrapolated by a
   weighted log-linear fit, and the table is made monotone. The resulting
   per-read error rates replace the platform defaults (kept within 1.5 orders
   of magnitude of them). On the dev Illumina reads the EM recovers the
   truth-based rates within ~15% (e.g. 10-bp homopolymer: 0.9% vs 0.8%).
   Illumina keeps the hand-fitted model, which is slightly better on dev.
1. **Candidates (pileup)**. SNVs from aligned bases with BQ >= 10 (8 for ONT);
   indels from CIGAR I/D operations that are not the first/last aligned
   operation, left-normalized; events > 150 bp are ignored (SVs). On Illumina,
   soft-clipped read ends (>= 15 bp) are re-anchored on the reference beyond
   the local tandem repeat to propose larger insertions/deletions that the
   aligner clipped instead of gapping. On long reads, bases within 15 (HiFi) /
   25 (ONT) bp of a clipped end are not used, and indel observations that
   differ only by sequencing errors (position +-6 bp, length +-15%) are merged
   into a consensus allele. Thresholds: >= 2 reads and AF >= 0.10 (SNV) /
   0.06 (indel) Illumina; 0.12/0.12 HiFi; 0.15/0.20 ONT.
2. **Clustering**. Each indel candidate gets a span covering every equivalent
   placement inside its repeat; spans +-15 bp are merged into zones. SNVs in a
   zone join that zone's cluster (haplotype path); other SNVs are genotyped per
   site (pileup path). Runtime guards: very long clusters are trimmed to their
   strongest candidates, and a cluster whose estimated pair-HMM work exceeds
   3e7 cells uses an evenly spaced subset of its reads.
3. **Pileup genotyping of isolated SNVs**. Per-read base likelihoods (bases
   with BQ >= 13 on Illumina; BQ capped at 50; bases within 20 bp of a soft-clip
   junction ignored), mapping error mixed in as P(mismap) = 10^(-MAPQ/10) with a
   uniform base model, diploid genotypes over ref + candidate alleles, het
   prior 1e-3, hom-alt = het/2. Error floors: 0.01 when a hom-alt genotype has
   to explain reference bases (mismapped reads/contamination; fixes het/hom
   confusion), and for long reads a small floor when hom-ref has to explain
   alt bases (systematic errors).
4. **Haplotype genotyping of indel clusters**. Candidate haplotypes: reference,
   each single candidate, read-supported combinations (allele patterns seen in
   >= 2 reads; the 4 best-supported always, more while fewer than 16
   haplotypes) and all compatible pairs for clusters of <= 4 candidates. Each
   read's segment overlapping the window (cluster span +- 25 bp; soft clips
   included on Illumina) is aligned to every haplotype with a glocal pair-HMM
   (forward algorithm, double precision with row rescaling, BQ capped at 40).
   Gap open and continuation are set per haplotype position from its repeat
   context: homopolymers and STRs (period 2-6) get a per-read indel error
   probability that grows with tract length (Illumina: values fitted to error
   rates measured on dev reads at variant-free loci; HiFi/ONT: measured on the
   input itself, see step 0), inside STRs the continuation is raised so whole-unit
   indels are cheap, and on long reads deletions are favoured in long
   homopolymers (under-called homopolymer lengths). Read evidence against a
   haplotype is capped by MAPQ/10 (max 4 log10 units on Illumina, 3 on long
   reads). Genotype = best pair
   of haplotypes under per-allele priors: SNV 1e-3; indel 1.25e-4 outside
   repeats and, inside a repeat, a fraction (0.3 Illumina, 0.1 HiFi, 0.03 ONT)
   of the per-locus polymorphism rate of that repeat, which was measured on
   the dev truth as a function of period and copy number (e.g. ~20% of 10-bp
   homopolymers carry an indel). Records are built from the alleles each
   haplotype of the best pair carries inside a group of overlapping alleles:
   adjacent alleles on one haplotype become one complex ALT (`0/1`), alleles
   on different haplotypes one multi-allelic record (`1/2`).
5. **Read-backed phasing (HiFi, ONT)**. Pass 1 genotypes all isolated SNVs;
   confident het SNVs (GQ >= 20, alt reads on both strands, allele fraction
   0.25-0.75) become markers. Markers are phased greedily
   along the chunk through the reads that span them (a block breaks where the
   reads disagree); each read gets a signed agreement score per block, turned
   into P(read on haplotype A). Pass 2 re-genotypes SNVs (removing the site's
   own contribution from the read scores) and genotypes indel clusters with
   these weights, summing over both haplotype orientations, so errors spread
   over both haplotypes no longer look like a het variant.
6. **Filtering / output**. QUAL = -10 log10 P(allele absent); records below
   the QUAL threshold are not written. The threshold adapts to the chunk's
   median depth (5 at <= 12x up to 20 at >= 28x). FILTER=LowQual (not scored)
   for: (a) mapping artifacts — 2 of 3 of: alt-supporting reads have mean MAPQ
   lower by > 15, proper-pair fraction lower by > 0.3, or mismatch burden higher
   by > 2 per 100 bp than ref-supporting reads (paralogous reads), or the
   mismatch-burden difference alone > 2.5 with allele fraction < 0.35 (reads
   of a paralog missing from the reference); (b) Illumina
   SNVs with strand odds ratio > 2.5 and mean alt base quality < 34 (depth
   >= 15; systematic sequencing errors); (c) long-read het SNVs with strand
   odds ratio > 4.5 (~10+ alt reads all from one strand; long reads come from
   either strand at random, so this is a strand-specific systematic error);
   (d) ONT/HiFi indels that only change
   the length of a homopolymer >= 16 / 22 bp (unreliable with these reads).

### Platform parameters

| | Illumina | HiFi | ONT |
|---|---|---|---|
| SNV / indel min AF | 0.10 / 0.06 | 0.12 / 0.12 | 0.15 / 0.20 |
| clip-end mask (candidates / genotyping) | 0 / 20 | 15 / 15 | 25 / 25 |
| homopolymer indel error, log10 per read (long reads: default before self-calibration) | -4.5 + 0.2(L-1), max -1 | -3.3 + 0.17(L-1), max -0.6 | -2.3 + 0.2(L-1), max -0.4 |
| deletion share in long homopolymers | 0.5 | 0.6 | 0.7 |
| phasing / self-calibration | no / no | yes / yes | yes / yes |
| repeat prior fraction | 0.3 | 0.1 | 0.03 |

## What runs where

Everything runs on the CPU; there is no GPU code. Measured on a full-size
(64 Mb, 16.7 M records, 869 MB) Illumina 35x BAM built by tiling the dev slice:
12.9 s wall at 8 threads, 1.1 GB peak RSS. A 64 Mb simulated 20x ONT set:
33-50 s (the development host was heavily shared), 1.5 GB. 100x HiFi: about
7 s per Mb of chr20.

## Development / evaluation (commands)

```
variantcaller/build.sh
VC_REGION=9900000-11100000 variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa out/dev.vcf 8
python3 scratch/evalvcf.py out/dev.vcf ../dev/mini/truth.vcf.gz ../dev/mini/confident.bed ../dev/mini/ref.fa out/dev
VC_SUBSAMPLE=0.29 VC_REGION=... variantcaller/run.sh ...      # ~10x emulation (read names hashed, mates kept together)
python3 scratch/simlr.py ../../dev/mini/ref.fa ../sim_ont ONT 30 1   # simulated long-read BAM+BAI+truth (also PACBIO)
python3 scratch/tile.py ../../dev/mini/reads.bam ../../dev/mini/ref.fa ../big 64   # full-size timing test
python3 scratch/hp_err2.py     # repeat indel error rates at variant-free loci (model fitting)
scratch/regress.sh             # all of the above
```

`scratch/` (outside the tool) holds the development scripts: `evalvcf.py`
runs `score.py`'s `validate_vcf` and a local haplotype-aware comparison
(proxy for vcfeval, with a repeat-context stratum). Environment variables used
only for development: `VC_REGION`, `VC_SUBSAMPLE`, `VC_PARAMS` (parameter
overrides, e.g. `VC_PARAMS=phasing=0,min_qual=10`), `VC_DEBUG=<pos>` (cluster
dump), `VC_VERBOSE`.

Dev results (proxy scorer, chr20:10-11 Mb, confident regions):

| data | mean F1 | notes |
|---|---|---|
| dev 35x | 0.997 | SNP 0.999, INDEL 0.996 (remaining "errors" are one haplotype-equivalent representation) |
| dev subsample 25x / 17x / 10x | 0.996 / 0.989 / 0.948 | 10x limited mostly by sites with a single alt read |
| simulated HiFi 30x / ONT 30x / noisy ONT 20x / ONT large indels | 1.000 / 1.000 / 0.996 / 0.999 | crude simulator, robustness only |
| simulated ONT with strand-specific systematic errors (25% / 50% of one strand's reads at 1 site per 2 kb) | 1.000 / 0.999 | without phasing: 0.996 / 0.967 (140 FP SNVs) |

Main improvements during development, in order: repeat-aware pair-HMM gap
model (INDEL F1 0.91 -> 0.99), hom-alt error floor, mapping-artifact filter,
repeat-context indel priors (10x: 0.928 -> 0.946), read-backed phasing for long
reads (noisy ONT sim: 0.90 -> 0.97), self-calibrated long-read error model
(noisy ONT sims: 0.9936 -> 0.9958, large-indel ONT sim 0.9959 -> 0.9987),
per-read evidence cap 3 -> 4 on Illumina (10x 0.9466 -> 0.9482).

Tried and rejected (no gain or worse on dev): calibration for Illumina
(homopolymers or STRs), a lower evidence cap against hom-alt genotypes,
Ti/Tv- and CpG-aware SNV priors, local-depth QUAL thresholds, keeping MAPQ-0
reads at low weight, a prior boost for complex (adjacent) alleles, a poly-G
strand filter, candidate masking near clips on Illumina, ordering candidate
haplotypes purely by read support, local de Bruijn assembly (not implemented:
CIGAR + soft-clip candidates already contain ~100% of the dev truth alleles).

## References

* RFC 1951 (DEFLATE); SAM/BAM format specification (BGZF, BAI, `CG` tag).
* Pair-HMM read likelihoods: Durbin et al., *Biological Sequence Analysis*;
  the read-vs-haplotype genotyping scheme follows the published description of
  GATK HaplotypeCaller (Poplin et al. 2018, bioRxiv 201178).
* Repeat-dependent indel error and prior ideas: published descriptions of
  DRAGEN/GATK DRAGstr; strand odds ratio as defined in GATK documentation.
* Read-backed phasing idea: WhatsHap / HapCUT papers (greedy variant here).
No code of any variant caller or library was used, linked or copied; all code
was written for this tool.
