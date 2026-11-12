# HapSieve 0.1.0

Germline SNV + short-indel caller for one diploid sample, for Illumina short reads,
PacBio HiFi and Oxford Nanopore reads aligned to GRCh38 (chr20). One self-contained
C++17 program (`src/hapsieve.cpp`, `src/io.hpp`), no external libraries, CPU only (no GPU code).

    variantcaller/build.sh                               # g++ -O3 -std=c++17 -pthread -> bin/hapsieve
    variantcaller/run.sh reads.bam ref.fa out.vcf 8      # builds first if bin/ is missing

## Algorithm

### I/O (written from the format specifications)
* Own DEFLATE decoder (RFC 1951: stored / fixed / dynamic Huffman, 10-bit fast table +
  canonical slow path), own BGZF reader with virtual-offset seeks, own BAM record parser
  (incl. the `CG:B,I` tag for CIGARs with more than 65535 operations, `=`/`X`, hard clips,
  missing qualities) and own FASTA reader.
* The `.bai` linear index (16 kb windows) gives the start offset of every 100 kb chunk; if
  the index is missing or unusable the BAM is scanned once to build the same table.
* Platform: first `@RG` line that has `PL:`; `PACBIO` -> HiFi model, `ONT`/`NANOPORE` ->
  ONT model, anything else or no `PL` -> Illumina model.
* Threads: chr20 is cut into 100 kb chunks; `threads` workers (each with its own file
  handle and decompressor) take chunks from an atomic counter; output is concatenated in
  chunk order, so the result is deterministic and sorted.

### Read filtering
Unmapped, secondary, QC-fail, duplicate (0x400) and supplementary (0x800) records are
dropped, as are reads with MAPQ < 5 (so MAPQ 0 never counts). There is no flat high MAPQ
cut-off: a read's influence is instead capped by its MAPQ (see genotype model).

### Candidate generation (pileup)
* Per position: depth and A/C/G/T counts of bases with BQ >= platform minimum
  (12 Illumina, 6 HiFi, 8 ONT; reads with missing or all-zero qualities get a flat default). Soft-clipped bases never enter the pileup; for long reads
  the first/last 20-30 read bases are ignored too.
* SNV candidate: alt count >= 2 (3 for long reads) and >= 10 % / 12 % / 15 % of the depth
  (Illumina / HiFi / ONT).
* Indel candidate: every CIGAR insertion/deletion (<= 50 bp) is shifted to its left-most
  equivalent position *for that read* (the shift stops at a read/reference mismatch so a
  neighbouring SNV keeps its position relative to the indel), identical alleles are counted;
  candidate if count >= 2 (>= 1 when depth <= 14, so that 10x data still seeds candidates;
  3 / 4 for HiFi / ONT) and >= 5 % / 15 % / 22 % of the depth.
* Short reads only: a soft clip of >= 12 bases is tested against the reference for a single
  deletion or insertion (<= 50 bp) at the clip boundary that makes the clipped bases match
  (>= 10 bases, <= 1 mismatch per 12); a hit counts as one more observation of that indel.
  This adds the long tandem-repeat alleles that the aligner clips instead of gapping.
* Aligned bases within 20 bp (50 bp for long reads) of a soft clip of >= 8 (20) bases get
  their base quality capped at 10: they neither seed candidates nor carry much weight later.
* Each indel candidate gets a span that covers the whole repeat tract it can slide in
  (right-shift extent on the reference).

### Windows and haplotypes (local re-alignment)
* Candidates whose spans are within 15 bp are merged into a window (at most 12 candidates,
  250 bp). Every window is genotyped by re-aligning reads to candidate haplotypes; isolated
  SNVs are simply windows with one candidate, so there is one model for everything.
* A haplotype = reference window (+25 bp flanks) with a compatible subset of the candidates
  applied. For each read the segment that maps into the window is extracted via its CIGAR
  (anchored at window edges when the read continues, free ends otherwise; for Illumina the
  neighbouring soft-clipped bases are included so clipped indel evidence is re-used).
* Read-vs-haplotype score: banded affine-gap DP (Viterbi, integer deci-phred costs).
  Mismatch cost from the (capped) base quality; gap-extension constant; **gap-open cost
  depends on the repeat context of the haplotype position** (homopolymer length, or copy
  number of period 2-6 tandem repeats) with one table per platform. The Illumina table was
  checked against the dev reads (per-read indel rate in homopolymers of each length at
  sites without truth variants: Q41 at 4 bp ... Q16 at 16 bp; a dinucleotide repeat of n
  copies behaves like a homopolymer of n+2 bases). HiFi and ONT tables are
  priors from the literature (HiFi: Q36 falling to Q7 at >= 15 bp homopolymers; ONT R10.4.1:
  Q26 falling to Q5 at >= 10 bp), so long homopolymers carry little indel evidence on ONT.
* Each read's cost is capped at (its best haplotype cost + min(10*MAPQ, cap)); cap = Q40 /
  Q30 / Q25. A mis-mapped or low-MAPQ read therefore cannot dominate.
* Illumina mates that overlap the same window are one DNA fragment: their relative costs
  are merged (element-wise maximum, counted once). On the 10x subsample all 18 two-read
  false SNVs were such mate pairs; this removes them.
* For long reads, tandem repeats with unit >= 2 are treated as half as error-prone as a
  homopolymer of the same copy number (long-read indel errors are mostly homopolymer errors).

### Genotype model
* Diploid likelihood of a haplotype pair: prod over reads of (P(r|h1)+P(r|h2))/2. For a
  homozygous non-reference pair a read that disagrees costs at most Q22 (a little
  contamination / mis-mapping tolerance), which fixes hom-alt sites being called het.
* Priors per variant: SNV het 1e-3, hom 5e-4; indel het 10^-3.5 (10^-3.8 HiFi, 10^-4 ONT).
  Indels that are repeat-unit changes get a prior boost that grows with the repeat length
  (up to 10^2.4): repeat tracts mutate more often, in step with their higher error rate.
  This lifted the 10x indel F1 from 0.89 to 0.95 without changing the 35x result.
  Two different alleles of one locus on the two haplotypes (compound het, typically two
  STR lengths) count as one multi-allelic event (larger prior + 10^-0.7), not as two
  independent rare variants.
* Search: all compatible subsets of the 6 best-supported candidates are enumerated as
  haplotypes and every unordered pair is scored (exhaustive, <= 64 haplotypes); windows
  with more candidates continue with greedy single-candidate state changes
  (absent / hap1 / hap2 / both) until the posterior stops improving.
* The best pair gives the genotypes directly (variant on both haplotypes = 1/1, on one =
  0/1, two different alleles at one VCF position on different haplotypes = one `1/2`
  record), so nearby variants are phased consistently within a window.
* QUAL = 10*log10 posterior ratio between the best pair and the same pair without the variant.
* Output: VCF 4.2, `FORMAT` = `GT:GQ` (unphased `0/1`, `1/1`, `1/2`), `INFO` = reads used and
  reads without / with the allele; only passing calls are written, all with `FILTER=PASS`.

### Read-backed phasing (HiFi and ONT only)
Every chunk (with 5 kb margins) is genotyped twice. Pass 1 (unphased) yields candidate
heterozygous SNVs (QUAL >= 40, >= 6 informative reads, no strand skew) together with the
allele each read supports. A site is kept for phasing only if a neighbouring site confirms
it over the reads they share: either the same reads carry both alt alleles (cis, Jaccard
>= 0.6) or every shared read carries exactly one of them (trans). Real het pairs pass
whatever their allele fraction; systematic errors, which hit reads of both haplotypes, do not.
Reads are then phased greedily along the chunk: each site is oriented by the vote of the
already-phased reads that cover it (sites that disagree with the existing phase are
skipped), each read accumulates a signed score, and a site covered by no phased read starts
a new block. Pass 2 re-genotypes every window with a phase-aware likelihood: a read of
haplotype A is scored against h1 with weight 0.97 and h2 with 0.03 (both orientations are
tried; unphased reads keep the 50/50 mixture). A real het indel in a noisy homopolymer then
shows up as a difference between the two read groups, while an error spread over both
haplotypes no longer looks like a het. Two phase-based call checks follow:
* a het SNV whose phased alt reads are split over both haplotypes (minority share >= 25 %,
  >= 6 phased alt reads) is dropped;
* a het whose alt reads sit on one haplotype that mostly carries the allele is
  "phase-confirmed" and exempt from the allele-balance filters (long reads give locally
  correlated haplotype coverage, so a true het can stay at 20 % for kilobases).

### Filters (calls that fail are not written)
* QUAL below 8 (SNV) / 5 (indel) for Illumina, 10 / 15 for HiFi, 12 / 20 for ONT.
* Allele-balance likelihood ratio: the reads of a het pair are re-scored with a free
  mixture fraction f; if the best f is far below 0.5 and beats f = 0.5 by more than 1.9
  log10 units (3.0 for indels) the call is dropped (systematic error / paralog), and if
  f >= 0.8 beats 0.5 by more than 4 the call becomes 1/1. Low-fraction SNVs (best f <= 0.2)
  use a limit of 1.5; the limit for SNVs with f in (0.2, 0.5) is 2.4. This test is
  depth-aware by construction: at 10x it almost never fires, at 35x it removes
  low-fraction artefacts; above 35 informative reads the limits grow with depth.
* Mean MAPQ of alt-supporting reads < 20, or < 30 and at least 15 below that of the reads
  that do not carry the variant (paralog signal).
* SNV strand artefacts (Illumina): two-sided binomial test of the alt reads' strand split
  (phred >= 25, or >= 13 when most alt support is not visible in the plain pileup, i.e.
  comes from clipped / low-quality read tails). Off for HiFi (no strand-specific errors). For ONT the strand test (phred >= 30) is applied to
  indels as well, since ONT systematic errors are strand specific.
* ONT only: indels inside homopolymers of >= 12 bp are not called (the platform cannot size
  them; they are evaluated but dropped); a het without phase support must also pass a
  stricter strand test, have a best-fit fraction above 0.25 (SNV) and QUAL >= 40 (indel).
* Memory guard: a chunk holding more than 200 Mb of read bases (collapsed repeats) is
  re-read keeping every 2nd, 4th, ... read; a window uses at most 160 reads; a read whose
  segment in a window differs from the reference span by more than 400 bp (SV) is skipped
  for that window; long-read CIGARs are walked with a per-read cursor.

### Repeats / indels
Handled by (1) read-aware left-normalisation and repeat-tract spans, (2) haplotype
re-alignment so every read is scored against each allele regardless of where the aligner
put the gap, (3) context dependent gap-open costs so that a few slipped reads in a long
homopolymer do not outweigh the reference, (4) multi-allelic `1/2` output for STRs.

### Robustness
A worker that hits an exception in a chunk (e.g. out of memory) drops that chunk's calls and
goes on; a BAM without reads on chr20 yields a single `RefCall` record so the VCF is never
empty; the output is identical for any thread count.

## Dev results (proxy scorer: position + alleles + genotype inside confident.bed)
* dev/mini 35x Illumina: SNP F1 0.9989, INDEL F1 0.9960 (the remaining differences are a
  representation-equivalent complex site).
* dev/mini subsampled to ~10x: SNP F1 0.971, INDEL F1 0.955 (same proxy; three other random
  10x subsamples: SNP 0.964-0.969, INDEL 0.941-0.963); ~21x: 0.998 / 0.992. At 10x most
  remaining SNV misses have a single alt read, and most "false" calls are het/hom errors.
* Simulated HiFi / ONT reads (truth haplotypes + homopolymer error model, true alignments,
  random gap placement, junk soft clips, CG tags, =/X CIGARs, hard-clipped supplementary
  records, and for ONT a dense set of systematic errors, half of them strand specific; a
  functional test of the long-read path, not an accuracy estimate): SNP F1 ~1.0 (HiFi) /
  0.985-0.99 (ONT with systematic errors), INDEL F1 ~0.99 (HiFi) / 0.83-0.89 (ONT, the
  misses are in long homopolymers). Read phases agreed with the simulated haplotypes in
  every block.
* Speed: 0.5 s wall for the 1 Mb dev slice; a synthetic 64 Mb / 35x BAM (dev slice tiled 64
  times, 1.1 GB) ran in 6.5 s wall, 41 CPU-s, 0.26 GB peak RSS at 8 threads.

## Known limits
* Long-read parameters (error tables, thresholds) are priors: no real HiFi/ONT data was
  available here, only simulations. ONT indels in homopolymers >= 12 bp are not attempted.
* No calls from reads with MAPQ < 5, and calls whose alt reads average MAPQ < 20 are
  dropped, so recall in the most similar segmental duplications is limited.
* Indels > 50 bp and alleles never seen in a CIGAR or soft clip are not called (no assembly).
* An experiment with cheaper within-unit gap extension in tandem repeats (stutter moves whole
  units) matched the measured dinucleotide error rates better but lost 10x indel recall on
  the dev truth, so it is left switched off (`strExt`, `diBonus` in `Params`).

## Commands used during development
    bash variantcaller/build.sh
    variantcaller/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa evalwork/out.vcf 8
    evalwork/go.sh          # scratch build outside the tool dir + 35x and 10x runs + proxy scores
    evalwork/lr.sh ont4 hifi3 ont1m hifi1m ontul   # long-read regression on the simulated sets
    variantcaller/bin/hapsieve ../dev/mini/reads.bam ../dev/mini/ref.fa evalwork/out.vcf 8 --debug evalwork/dbg.tsv
    variantcaller/bin/hapsieve ../dev/mini/reads.bam ../dev/mini/ref.fa /dev/null 1 --win 10540100   # dump one window (candidates, pair likelihoods)
    python3 evalwork/ev.py ../dev/mini/truth.vcf.gz ../dev/mini/confident.bed evalwork/out.vcf evalwork/diff.tsv   # proxy scorer
    python3 evalwork/lab.py evalwork/dbg.tsv > evalwork/lab.tsv        # label per-call features with dev truth (threshold tuning)
    python3 evalwork/subsample.py 0.2857 evalwork/sub10.bam            # ~10x subsample (by read-name hash), run without .bai
    python3 evalwork/calib.py ; python3 evalwork/calib2.py             # empirical homopolymer/STR indel error rates of the dev reads
    python3 evalwork/stress.py ; variantcaller/bin/hapsieve evalwork/stress.bam ../dev/mini/ref.fa o.vcf 8   # 2000x pile-up stress test
    SIM_SYS=1 SIM_HPX=2 python3 evalwork/simlr.py ont evalwork/ontx.bam   # ONT with systematic errors / scaled homopolymer error
    python3 evalwork/simlr.py hifi evalwork/hifi.bam ; python3 evalwork/simlr.py ont evalwork/ont.bam   # simulated long reads
    variantcaller/bin/hapsieve evalwork/ont.bam ../dev/mini/ref.fa evalwork/out_ont.vcf 8 [--nophase]   # phasing on/off
    python3 evalwork/tile.py 64 evalwork/big ; /usr/bin/time -v variantcaller/run.sh evalwork/big.bam evalwork/big.fa evalwork/big.vcf 8   # scale test
    variantcaller/bin/hapsieve ../dev/mini/reads.bam ../dev/mini/ref.fa o.vcf 8 --maxbases 1500000   # memory-guard path
    SIM_CG=1 SIM_EQX=1 python3 evalwork/simlr.py hifi evalwork/hifi2.bam 10000000 10200000   # CG tag, =/X, clips, supplementary
    python3 -c "validate_vcf from ../score.py on every output"         # contract check
(the helper scripts live outside the tool directory; the tool itself embeds no variant list
and never reads a truth file).

## References consulted (ideas only, no code copied)
* SAM/BAM format specification (BGZF, BAM records, BAI linear index, CG tag); RFC 1951.
* Li 2011 (samtools/MAQ genotype likelihoods, capping base quality by mapping quality).
* Poplin et al. 2018 (GATK HaplotypeCaller: candidate haplotypes + read-haplotype likelihoods).
* Albers et al. 2011 (Dindel) and Rimmer et al. 2014 (Platypus): candidate-haplotype
  re-alignment with homopolymer-dependent indel error rates.
* Zheng et al. 2022 (Clair3) and Shafin et al. 2021 (PEPPER) for the long-read error profile.
