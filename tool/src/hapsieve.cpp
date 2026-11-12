// HapSieve: germline small-variant caller (SNVs + short indels) for Illumina, PacBio HiFi and ONT.
// Pipeline per genomic chunk:
//   1. read BAM records (own BGZF/BAM reader), filter
//   2. pileup: base counts + left-normalised CIGAR indels -> candidate alleles
//   3. cluster candidates into windows, build candidate haplotypes (reference + candidate subsets)
//   4. re-align every read segment to every haplotype (banded affine-gap DP, base qualities,
//      repeat-context dependent gap-open costs per platform)
//   5. greedy diploid haplotype-pair search maximising the posterior, per-variant QUAL
//   6. filters (posterior, allele-balance likelihood ratio, strand, support) -> VCF
#include "io.hpp"
#include <cmath>
#include <exception>
#include <thread>
#include <atomic>
#include <mutex>
#include <unordered_map>

static const int INF = 1 << 28;

struct Params {
    int platform = 0;
    int minMQ = 5, minBQ = 12, qcap = 37;
    int snvMinCount = 2; double snvMinFrac = 0.10;
    int indMinCount = 2; double indMinFrac = 0.05;
    int lowDp = 14, indMinCountLow = 1;   // at low depth a single CIGAR observation seeds an indel candidate
    int flank = 25, bandW = 6, gapExt = 100;
    int gapCost[32];
    int ilCost[21];
    double priBoostScale = 0.8, priBoostMax = 2.4;
    double priCoHet = -0.7;   // extra log10 prior for the second allele of a compound het at one locus
    double strScale = 1.0;   // tandem repeats (unit >= 2) relative to homopolymers of the same copy number
    int diBonus = 2;          // dinucleotide repeat of n copies ~ homopolymer of n + diBonus bases (gap-open table)
    int strExt = 100;         // gap-extension cost (deci-phred) inside tandem repeats with unit >= 2 (= gapExt: off)
    int matchC[100], misC[100];
    int capMax = 400, homCap = 220;
    double priSnvHet = -3.0, priSnvHom = -3.3, priIndHet = -3.5, priIndHom = -3.8;
    double minQualSnv = 8, minQualInd = 5;
    double abMaxSnv = 2.4, abMaxLow = 1.5, abMaxInd = 3.0, abMaxHigh = 12.0, abHomConv = 4.0;
    double minMqAlt = 20, sbaMax = 25, sbaMax2 = 13, sbaMaxInd = 1e9;
    size_t maxChunkBases = 200u << 20;   // per-chunk read memory guard (bases); beyond it reads are subsampled
    bool useClips = true;
    bool clipCands = true;   // derive indel candidates from soft clips (short reads)
    int maxIndel = 50;
    int mergeDist = 15;
    int maxReads = 160;
    double hapMinorMax = 0.25;
    int maxIndelCtx = 1000;
    bool phasing = true; double phaseMinQual = 40, phaseEps = 0.03;
    int maxExh = 6;       // exhaustive haplotype enumeration over this many candidates
    int chunk = 100000;
    int endSkip = 0;      // ignore candidate evidence this close to read ends
    int clipMin = 8, clipGuard = 20;   // soft clips of >= clipMin bases degrade the adjacent clipGuard aligned bases
    void init(int plat) {
        platform = plat;
        static const int il[21] = {45,45,45,43,41,39,36,33,30,27,25,23,21,19,17,16,15,14,13,12,10};
        static const int hf[21] = {36,36,34,31,27,24,21,18,16,14,12,11,10,9,8,7,7,7,7,7,7};
        static const int on[21] = {26,26,24,21,17,14,11,9,7,6,5,5,5,5,5,5,5,5,5,5,5};
        const int* t = il;
        if (plat == 1) {
            t = hf; minBQ = 6; qcap = 30; snvMinCount = 3; snvMinFrac = 0.12; indMinCount = 3; indMinFrac = 0.15;
            gapExt = 80; capMax = 300; useClips = false; clipCands = false; bandW = 8; endSkip = 20; clipMin = 20; clipGuard = 50; strScale = 0.5; diBonus = 2; strExt = gapExt;
            priIndHet = -3.8; priIndHom = -4.1; minQualSnv = 10; minQualInd = 15; sbaMax = 1e9; sbaMax2 = 1e9;
        } else if (plat == 2) {
            t = on; minBQ = 8; qcap = 22; snvMinCount = 3; snvMinFrac = 0.15; indMinCount = 4; indMinFrac = 0.22;
            gapExt = 60; capMax = 250; useClips = false; clipCands = false; bandW = 10; endSkip = 30; clipMin = 20; clipGuard = 50; strScale = 0.5; diBonus = 2; strExt = gapExt;
            priIndHet = -4.0; priIndHom = -4.3; priBoostScale = 0.4; maxIndelCtx = 12; minQualSnv = 12; minQualInd = 20; sbaMax = 30; sbaMax2 = 1e9; sbaMaxInd = 30;
        }
        for (int i = 0; i < 32; i++) gapCost[i] = 10 * t[std::min(i, 20)];
        for (int i = 0; i < 21; i++) ilCost[i] = il[i];
        for (int q = 0; q < 100; q++) {
            int qq = std::min(q, qcap);
            double e = pow(10.0, -qq / 10.0);
            if (e > 0.75) e = 0.75;
            matchC[q] = (int)lround(-100.0 * log10(1.0 - e));
            misC[q] = (int)lround(-100.0 * log10(e / 3.0));
        }
    }
};

struct Read {
    int pos, end;
    u32 cigOff, nCig, seqOff, len;
    u8 mq; bool rev;
    int clipL, clipR;
    u64 nh;     // hash of the read name (mates share it)
    int dbgHap; // development aid (simulated reads only)
};

struct Cand {
    int pos, dlen; std::string ins;   // replace ref[pos,pos+dlen) by ins
    int count, dp, start, end; bool snv;
    double priBoost = 0;   // log10 prior boost for repeat-unit indels (repeat tracts mutate more often)
    int ctx = 1;           // homopolymer length at the candidate
};

struct CigCur { u32 k; int refPos, ri, a; };

struct Seg {
    const u8* b; const u8* q; int n;
    int js, dl, endOff; bool leftAnch, rightAnch;
    int mq; bool rev; u64 nh; int ridx;
};

struct Call {
    int pos, dlen; std::string ins;
    int gt;        // 1 het, 2 hom
    int hap;       // 1: h1, 2: h2, 3: both
    double qual, ab, gq, abF, fs, sba;
    int adRef, adAlt, altF, altR, refF, refR, nr, k, count, dp; bool snv;
    double mqAlt, mqRef;
    double hapMinor = -1;   // share of phased alt reads on the minority haplotype (-1: not phased)
    bool phaseOK = false;   // het confirmed by phase: alt reads on one haplotype, which mostly carries the allele
    int win, ctx = 1;
    int obsStart = 0, obsN = 0;   // per-read allele observations (long-read phasing)
};

struct Ctx {
    Params P;
    std::string refRaw;          // upper-case letters
    std::vector<u8> ref;         // codes
    int L = 0, tid = -1;
    std::vector<u64> lin;
    std::string bamPath;
    FILE* dbg = nullptr;
    int dbgWin = -1000;
    std::mutex dbgMu;
    double lt[1024];             // log10(0.5*(1+10^(-d/100)))
    double ltp[2047];            // log10((1-eps)+eps*10^(-d/100)), d in [-1023,1023]: phased read
};

struct Work {
    std::vector<Read> reads;
    std::vector<u32> cig;
    std::vector<u8> seq, qual, rec;
    std::vector<u32> cnt, dp;
    std::vector<int> M0, I0, D0, M1, I1, D1, goD, goI, geD, geI, eff, effRaw, hp;
    std::vector<u8> hap;
    std::vector<Seg> segs;
    std::unordered_map<u32, std::vector<int>> cache;
    std::vector<CigCur> cur;                   // per read: CIGAR cursor for extractSeg
    std::vector<int> cmin, capv, mate;
    std::vector<int> phScore, phBlock;          // per read: haplotype vote sum / phase block
    std::vector<signed char> segPh;             // per window segment: +1 / -1 / 0
    bool usePhase = false;
    std::vector<std::pair<int, int>> obsFlat;   // (read index, +1 alt / -1 ref)
    std::vector<std::pair<u64, int>> nameIdx;
    std::vector<std::vector<int>> winReads;
};

static const u8 NT16[16] = {4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4};

// ---------------------------------------------------------------- read loading
// returns false when the chunk holds more read bases than the guard allows (caller retries with a larger keepEvery)
static bool loadReads(const Ctx& C, Bgzf& bz, int lo, int hi, Work& W, int keepEvery) {
    W.reads.clear(); W.cig.clear(); W.seq.clear(); W.qual.clear();
    u64 serial = 0;
    size_t w = (size_t)(lo >> 14);
    u64 voff = 0;
    while (w < C.lin.size() && C.lin[w] == 0) w++;
    if (w >= C.lin.size()) return true;
    voff = C.lin[w];
    if (!bz.seek(voff)) return true;
    u8 b4[4];
    std::vector<u32> cgTmp;
    for (;;) {
        if (!bz.read(b4, 4)) break;
        u32 bs = ld32(b4);
        if (bs < 32 || bs > (1u << 30)) break;
        if (W.rec.size() < bs) W.rec.resize(bs + bs / 4);
        if (!bz.read(W.rec.data(), bs)) break;
        const u8* r = W.rec.data();
        int tid = (int)ld32(r), pos = (int)ld32(r + 4);
        if (tid != C.tid) { if (tid < 0 || tid > C.tid) break; else continue; }
        if (pos >= hi) break;
        int lname = r[8], mq = r[9];
        u32 ncig = ld16(r + 12), flag = ld16(r + 14), lseq = ld32(r + 16);
        if (flag & (0x4 | 0x100 | 0x200 | 0x400 | 0x800)) continue;
        if (mq < C.P.minMQ || lseq == 0) continue;
        const u8* cp = r + 32 + lname;
        const u8* sp = cp + 4 * (size_t)ncig;
        const u8* qp = sp + (lseq + 1) / 2;
        const u8* ap = qp + lseq;
        const u8* rend = r + bs;
        if (ap > rend) continue;
        const u8* cigSrc = cp; u32 nc = ncig;
        if (ncig == 2) {
            u32 c0 = ld32(cp), c1 = ld32(cp + 4);
            if ((c0 & 15) == 4 && (c0 >> 4) == lseq && (c1 & 15) == 3) {
                // real CIGAR is in the CG:B,I tag
                const u8* a = ap; bool found = false;
                while (a + 3 <= rend) {
                    char t0 = (char)a[0], t1 = (char)a[1], ty = (char)a[2]; a += 3;
                    if (ty == 'A' || ty == 'c' || ty == 'C') a += 1;
                    else if (ty == 's' || ty == 'S') a += 2;
                    else if (ty == 'i' || ty == 'I' || ty == 'f') a += 4;
                    else if (ty == 'Z' || ty == 'H') { while (a < rend && *a) a++; a++; }
                    else if (ty == 'B') {
                        if (a + 5 > rend) break;
                        char st = (char)a[0]; u32 n = ld32(a + 1); a += 5;
                        int es = (st == 'c' || st == 'C') ? 1 : (st == 's' || st == 'S') ? 2 : 4;
                        if (t0 == 'C' && t1 == 'G' && es == 4 && a + 4 * (size_t)n <= rend) {
                            cgTmp.resize(n);
                            memcpy(cgTmp.data(), a, 4 * (size_t)n);
                            found = true; break;
                        }
                        a += (size_t)es * n;
                    } else break;
                }
                if (!found) continue;
                cigSrc = (const u8*)cgTmp.data(); nc = (u32)cgTmp.size();
            }
        }
        // reference end, clips
        int end = pos; int clipL = 0, clipR = 0; bool seenAl = false; u32 qlen = 0;
        for (u32 i = 0; i < nc; i++) {
            u32 c = ld32(cigSrc + 4 * (size_t)i); int op = c & 15; int l = (int)(c >> 4);
            if (op == 0 || op == 7 || op == 8) { end += l; qlen += l; seenAl = true; clipR = 0; }
            else if (op == 2 || op == 3) { end += l; }
            else if (op == 1) { qlen += l; }
            else if (op == 4) { qlen += l; if (!seenAl) clipL += l; else clipR += l; }
        }
        if (qlen != lseq) continue;
        if (end <= lo || end <= pos) continue;
        if (keepEvery > 1 && (serial++ % (u64)keepEvery) != 0) continue;
        if (W.seq.size() + lseq > C.P.maxChunkBases) return false;
        Read rd;
        rd.pos = pos; rd.end = end; rd.mq = (u8)mq; rd.rev = (flag & 16) != 0;
        rd.cigOff = (u32)W.cig.size(); rd.nCig = nc; rd.seqOff = (u32)W.seq.size(); rd.len = lseq;
        rd.clipL = clipL; rd.clipR = clipR; rd.dbgHap = r[32] == '1' ? 1 : 0;
        { u64 hsh = 1469598103934665603ULL; for (int i = 0; i + 1 < lname; i++) { hsh ^= r[32 + i]; hsh *= 1099511628211ULL; } rd.nh = hsh; }
        size_t co = W.cig.size(); W.cig.resize(co + nc);
        memcpy(W.cig.data() + co, cigSrc, 4 * (size_t)nc);
        size_t so = W.seq.size(); W.seq.resize(so + lseq); W.qual.resize(so + lseq);
        u8* sd = W.seq.data() + so;
        for (u32 i = 0; i < lseq; i++) sd[i] = NT16[(sp[i >> 1] >> ((~i & 1) << 2)) & 15];
        u8* qd = W.qual.data() + so;
        // missing (0xff) or all-zero qualities: fall back to a flat platform-typical value
        bool noQual = qp[0] == 0xff;
        if (!noQual) { u8 mx = 0; for (u32 i = 0; i < lseq && mx < 2; i++) if (qp[i] > mx) mx = qp[i]; noQual = mx < 2; }
        if (noQual) memset(qd, C.P.platform == 1 ? 30 : 20, lseq);
        else memcpy(qd, qp, lseq);
        // aligned bases next to a soft clip are unreliable: cap their quality
        if (clipL >= C.P.clipMin) { u32 e = std::min(lseq, (u32)(clipL + C.P.clipGuard)); for (u32 i = clipL; i < e; i++) if (qd[i] > 10) qd[i] = 10; }
        if (clipR >= C.P.clipMin) { u32 e = lseq - clipR, b0 = e > (u32)C.P.clipGuard ? e - C.P.clipGuard : 0; for (u32 i = b0; i < e; i++) if (qd[i] > 10) qd[i] = 10; }
        W.reads.push_back(rd);
    }
    return true;
}

// ---------------------------------------------------------------- indel normalisation
// (left-shifting of read indels is done inline in the pile-up pass, where the read bases are known)
static int rightExtent(const std::vector<u8>& ref, int L, int pos, int dlen, const std::string& ins) {
    int k = 0;
    if (dlen > 0) { while (pos + dlen + k < L && ref[pos + dlen + k] == ref[pos + k] && k < 300) k++; return pos + dlen + k; }
    int n = (int)ins.size();
    while (pos + k < L && ref[pos + k] == (u8)ins[k % n] && k < 300) k++;
    return pos + k;
}

// Explain a soft clip by a single indel at the clip boundary (short reads): the aligner clips a read
// end rather than open a long gap near it. clip = the clipped bases; p = reference position of the
// boundary; right = clip follows the aligned part. Returns true and (pos, dlen, ins) on success.
static bool clipIndel(const std::vector<u8>& ref, int L, const u8* clip, int m, int p, bool right, int maxIndel,
                      int& pos, int& dlen, std::string& ins) {
    auto mism = [&](const u8* a, int refStart, int n) {
        int x = 0;
        for (int i = 0; i < n; i++) { int rp = refStart + i; if (rp < 0 || rp >= L || a[i] > 3 || ref[rp] != a[i]) x++; }
        return x;
    };
    int bestScore = 1 << 30, bestKind = 0, bestLen = 0;
    for (int d = 1; d <= maxIndel; d++) {   // deletion of d reference bases
        int n = std::min(m, 30); if (n < 10) break;
        int x = right ? mism(clip, p + d, n) : mism(clip + m - n, p - d - n, n);
        if (x * 12 <= n) { int sc = x * 100 + d; if (sc < bestScore) { bestScore = sc; bestKind = 1; bestLen = d; } if (x == 0) break; }
    }
    for (int il = 1; il <= maxIndel && m - il >= 10; il++) {   // insertion of il clipped bases
        int n = std::min(m - il, 30);
        int x = right ? mism(clip + il, p, n) : mism(clip + m - il - n, p - n, n);
        if (x * 12 <= n) { int sc = x * 100 + il; if (sc < bestScore) { bestScore = sc; bestKind = 2; bestLen = il; } if (x == 0) break; }
    }
    if (!bestKind) return false;
    ins.clear();
    if (bestKind == 1) {
        dlen = bestLen; pos = right ? p : p - bestLen;
        if (pos < 1 || pos + dlen >= L) return false;
        while (pos > 1 && ref[pos - 1] == ref[pos + dlen - 1] && ref[pos - 1] < 4) pos--;
    } else {
        dlen = 0; pos = p;
        const u8* src = right ? clip : clip + m - bestLen;
        for (int i = 0; i < bestLen; i++) { if (src[i] > 3) return false; ins.push_back((char)src[i]); }
        if (pos < 1 || pos >= L) return false;
        // left-normalise on the reference
        while (pos > 1 && ref[pos - 1] < 4 && ref[pos - 1] == (u8)ins.back()) { ins.insert(ins.begin(), ins.back()); ins.pop_back(); pos--; }
    }
    return true;
}

// ---------------------------------------------------------------- haplotype scoring
static void gapCosts(const u8* h, int m, const Params& P, Work& W) {
    // eff: platform-specific effective repeat length (drives gap-open cost);
    // effRaw: homopolymer bases / STR copies (repeat-mutation prior); hp: homopolymer run length
    W.eff.assign(m + 1, 1); W.effRaw.assign(m + 1, 1); W.hp.assign(m + 1, 1);
    W.geD.assign(m + 1, P.gapExt); W.geI.assign(m + 2, P.gapExt);
    int* eff = W.eff.data(); int* raw = W.effRaw.data(); int* hp = W.hp.data();
    for (int i = 0; i < m;) { int j = i; while (j < m && h[j] == h[i]) j++; int l = j - i; for (int k = i; k < j; k++) { eff[k] = l; raw[k] = l; hp[k] = l; } i = j; }
    for (int u = 2; u <= 6; u++) {
        int i = u;
        while (i < m) {
            if (h[i] == h[i - u]) {
                int s = i; while (i < m && h[i] == h[i - u]) i++;
                int copies = (i - s + u) / u;
                int e = copies + (u == 2 ? 2 : 0);
                int es = (int)((copies + (u == 2 ? P.diBonus : 0)) * P.strScale + 0.5);
                if (copies >= 2) for (int k = s - u; k < i; k++) { if (raw[k] < e) raw[k] = e; if (eff[k] < es) eff[k] = es; }
                // stutter moves whole units: inside a real tandem repeat the rest of the unit is cheap
                if (copies >= 3 && hp[s] < u) for (int k = s - u; k < i; k++) if (W.geD[k] > P.strExt) W.geD[k] = P.strExt;
            } else i++;
        }
    }
    W.goD.resize(m + 1); W.goI.resize(m + 2);
    for (int k = 0; k < m; k++) W.goD[k] = P.gapCost[std::min(eff[k], 31)];
    for (int j = 0; j <= m; j++) {
        int c = INF, g = P.gapExt;
        if (j > 0) { c = W.goD[j - 1]; g = W.geD[j - 1]; }
        if (j < m) { c = std::min(c, W.goD[j]); g = j > 0 ? std::min(g, W.geD[j]) : W.geD[j]; }
        W.goI[j] = c; W.geI[j] = g;
    }
}

static int alignSeg(const Seg& s, const u8* hap, int m, int lenDiff, const Params& P, Work& W) {
    int n = s.n;
    int dS = s.js, dE = s.js - s.dl;
    int lo = std::min(dS, dE) + std::min(0, lenDiff) - P.bandW;
    int hi = std::max(dS, dE) + std::max(0, lenDiff) + P.bandW;
    size_t need = (size_t)m + 4;
    if (W.M0.size() < need) { W.M0.resize(need); W.I0.resize(need); W.D0.resize(need); W.M1.resize(need); W.I1.resize(need); W.D1.resize(need); }
    int* Mp = W.M0.data() + 1; int* Ip = W.I0.data() + 1; int* Dp = W.D0.data() + 1;
    int* Mc = W.M1.data() + 1; int* Ic = W.I1.data() + 1; int* Dc = W.D1.data() + 1;
    const int* goD = W.goD.data(); const int* goI = W.goI.data();
    const int* geD = W.geD.data(); const int* geI = W.geI.data();
    int jlo = std::max(0, lo), jhi = std::min(m, hi);
    if (jlo > jhi) return INF;
    Mp[jlo - 1] = Ip[jlo - 1] = Dp[jlo - 1] = INF;
    for (int j = jlo; j <= jhi; j++) { Mp[j] = INF; Ip[j] = INF; Dp[j] = INF; }
    if (s.leftAnch) {
        if (dS < jlo || dS > jhi) return INF;
        Mp[dS] = 0;
        for (int j = dS + 1; j <= jhi; j++) Dp[j] = std::min(Mp[j - 1] + goD[j - 1], Dp[j - 1] + geD[j - 1]);
    } else {
        for (int j = jlo; j <= jhi; j++) Mp[j] = 0;
    }
    Mp[jhi + 1] = Ip[jhi + 1] = Dp[jhi + 1] = INF;
    for (int i = 1; i <= n; i++) {
        int cjlo = std::max(0, i + lo), cjhi = std::min(m, i + hi);
        if (cjlo > cjhi) return INF;
        Mc[cjlo - 1] = Ic[cjlo - 1] = Dc[cjlo - 1] = INF;
        u8 b = s.b[i - 1]; int q = s.q[i - 1]; if (q > 99) q = 99;
        int mc = P.matchC[q], xc = P.misC[q];
        if (b > 3) xc = mc;
        int j = cjlo;
        if (j == 0) { Mc[0] = INF; Dc[0] = INF; Ic[0] = std::min(Mp[0] + goI[0], Ip[0] + geI[0]); j = 1; }
        for (; j <= cjhi; j++) {
            int iv = std::min(Mp[j] + goI[j], Ip[j] + geI[j]);
            int best = std::min(Mp[j - 1], std::min(Ip[j - 1], Dp[j - 1]));
            u8 hb = hap[j - 1];
            int mv = best + ((hb == b || hb > 3) ? mc : xc);
            int dv = std::min(Mc[j - 1] + goD[j - 1], Dc[j - 1] + geD[j - 1]);
            Mc[j] = mv; Ic[j] = iv; Dc[j] = dv;
        }
        Mc[cjhi + 1] = Ic[cjhi + 1] = Dc[cjhi + 1] = INF;
        std::swap(Mp, Mc); std::swap(Ip, Ic); std::swap(Dp, Dc);
        jlo = cjlo; jhi = cjhi;
    }
    if (s.rightAnch) {
        int jf = m - s.endOff;
        if (jf < jlo || jf > jhi) return INF;
        return std::min(Mp[jf], std::min(Ip[jf], Dp[jf]));
    }
    int best = INF;
    for (int j = jlo; j <= jhi; j++) best = std::min(best, std::min(Mp[j], Ip[j]));
    return best;
}

static bool extractSeg(const Ctx& C, Work& W, const Read& r, int a, int b, int ws, int we, Seg& s) {
    s.ridx = (int)(&r - W.reads.data());
    const u32* cg = W.cig.data() + r.cigOff;
    // windows come in increasing order: resume the CIGAR walk where the previous window of this
    // read started instead of at the read start (long reads have thousands of operations)
    CigCur& cur = W.cur[s.ridx];
    if (a < cur.a) { cur.k = 0; cur.refPos = r.pos; cur.ri = 0; }
    u32 k0 = cur.k; int refPos = cur.refPos, ri = cur.ri;
    for (; k0 < r.nCig; k0++) {
        int op = cg[k0] & 15, l = (int)(cg[k0] >> 4);
        int rl = (op == 0 || op == 2 || op == 3 || op == 7 || op == 8) ? l : 0;
        int ql = (op == 0 || op == 1 || op == 4 || op == 7 || op == 8) ? l : 0;
        if (refPos + rl > a || (rl == 0 && refPos >= a)) break;
        refPos += rl; ri += ql;
    }
    cur.k = k0; cur.refPos = refPos; cur.ri = ri; cur.a = a;
    int i1 = -1, i2 = -1, sS = 0, sE = 0;
    for (u32 k = k0; k < r.nCig; k++) {
        int op = cg[k] & 15, l = (int)(cg[k] >> 4);
        if (op == 0 || op == 7 || op == 8) {
            int s0 = std::max(refPos, a), e0 = std::min(refPos + l, b);
            if (s0 < e0) {
                if (i1 < 0) { i1 = ri + (s0 - refPos); sS = s0; }
                i2 = ri + (e0 - refPos); sE = e0;
            }
            refPos += l; ri += l;
        } else if (op == 1 || op == 4) ri += l;
        else if (op == 2 || op == 3) refPos += l;
        if (refPos >= b) break;
    }
    if (i1 < 0) return false;
    int extL = 0, extR = 0;
    if (r.pos >= a) {
        s.leftAnch = false;
        if (C.P.useClips) { extL = std::min(r.clipL, r.pos - a); i1 -= extL; }
        s.js = sS - a - extL;
    } else {
        s.js = sS - a;
        s.leftAnch = sS < ws - 3;
    }
    if (r.end <= b) {
        s.rightAnch = false;
        if (C.P.useClips) { extR = std::min(r.clipR, b - r.end); i2 += extR; }
        s.endOff = 0;
    } else {
        s.rightAnch = sE > we + 3;
        s.endOff = b - sE;
    }
    s.n = i2 - i1;
    if (s.n < 1) return false;
    s.b = W.seq.data() + r.seqOff + i1; s.q = W.qual.data() + r.seqOff + i1;
    s.dl = s.n - ((sE - sS) + extL + extR);
    // a read with a large SV inside the window cannot inform small-variant haplotypes and would blow up the band
    if (s.dl > 400 || s.dl < -400) return false;
    s.mq = r.mq; s.rev = r.rev; s.nh = r.nh;
    return true;
}

struct WinEval {
    const Ctx& C; Work& W; const std::vector<Cand>& wc; int a, b;
    WinEval(const Ctx& c, Work& w, const std::vector<Cand>& v, int a_, int b_) : C(c), W(w), wc(v), a(a_), b(b_) {}
    // overlapping mates are one fragment: keep the stronger of the two relative costs once
    void mergeMates(std::vector<int>& cost) const {
        for (size_t j = 0; j < W.mate.size(); j++) {
            int i = W.mate[j];
            if (i < 0) continue;
            if (cost[j] > cost[i]) cost[i] = cost[j];
            cost[j] = 0;
        }
    }
    bool compatible(u32 mask) const {
        int cur = -1, lastPos = -1; bool lastIns = false;
        for (size_t i = 0; i < wc.size(); i++) if (mask >> i & 1) {
            if (wc[i].pos < cur) return false;
            if (wc[i].pos == lastPos && !(lastIns && wc[i].dlen > 0)) return false;
            lastPos = wc[i].pos; cur = wc[i].pos + wc[i].dlen; lastIns = wc[i].dlen == 0;
        }
        return true;
    }
    const std::vector<int>& eval(u32 mask) {
        auto it = W.cache.find(mask);
        if (it != W.cache.end()) return it->second;
        std::vector<u8>& h = W.hap; h.clear();
        int cur = a;
        for (size_t i = 0; i < wc.size(); i++) if (mask >> i & 1) {
            const Cand& c = wc[i];
            h.insert(h.end(), C.ref.begin() + cur, C.ref.begin() + c.pos);
            for (char ch : c.ins) h.push_back((u8)ch);
            cur = c.pos + c.dlen;
        }
        h.insert(h.end(), C.ref.begin() + cur, C.ref.begin() + b);
        int m = (int)h.size(), lenDiff = m - (b - a);
        gapCosts(h.data(), m, C.P, W);
        std::vector<int> cost(W.segs.size());
        bool capped = !W.capv.empty();
        for (size_t r = 0; r < W.segs.size(); r++) {
            int c = alignSeg(W.segs[r], h.data(), m, lenDiff, C.P, W);
            if (capped) { c -= W.cmin[r]; if (c > W.capv[r]) c = W.capv[r]; }
            cost[r] = c;
        }
        if (capped) mergeMates(cost);
        return W.cache.emplace(mask, std::move(cost)).first->second;
    }
    // likelihood of the unordered haplotype pair; a homozygous non-reference pair tolerates a
    // small fraction of reads from elsewhere (contamination / mis-mapping): cost capped at homCap
    double pairLL(u32 m1, u32 m2) {
        const std::vector<int>& x = eval(m1); const std::vector<int>& y = eval(m2);
        double s = 0;
        if (m1 == m2 && m1 != 0) {
            int hc = C.P.homCap;
            for (size_t r = 0; r < x.size(); r++) s += -std::min(x[r], hc) / 100.0;
            return s;
        }
        if (W.usePhase && m1 != m2) return std::max(orderedLL(x, y), orderedLL(y, x));
        for (size_t r = 0; r < x.size(); r++) {
            int c1 = x[r], c2 = y[r];
            int mn = std::min(c1, c2), d = std::abs(c1 - c2);
            s += -mn / 100.0 + C.lt[d > 1023 ? 1023 : d];
        }
        return s;
    }
    // x is the haplotype of phase +1, y of phase -1; unphased reads use the 50/50 mixture
    double orderedLL(const std::vector<int>& x, const std::vector<int>& y) const {
        double s = 0;
        for (size_t r = 0; r < x.size(); r++) {
            int c1 = x[r], c2 = y[r]; int ph = W.segPh[r];
            if (ph == 0) {
                int mn = std::min(c1, c2), d = std::abs(c1 - c2);
                s += -mn / 100.0 + C.lt[d > 1023 ? 1023 : d];
            } else {
                if (ph < 0) std::swap(c1, c2);
                int d = c2 - c1; if (d > 1023) d = 1023; if (d < -1023) d = -1023;
                s += -c1 / 100.0 + C.ltp[d + 1023];
            }
        }
        return s;
    }
    double varPrior(size_t i, bool hom) const {
        if (wc[i].snv) return hom ? C.P.priSnvHom : C.P.priSnvHet;
        return (hom ? C.P.priIndHom : C.P.priIndHet) + wc[i].priBoost;
    }
    double prior(u32 m1, u32 m2) const {
        double p = 0; u32 u = m1 | m2, both = m1 & m2, o1 = m1 & ~m2, o2 = m2 & ~m1;
        for (size_t i = 0; i < wc.size(); i++) if (both >> i & 1) p += varPrior(i, true);
        // two different alleles of one locus on the two haplotypes (compound het, e.g. STR lengths)
        // are one multi-allelic event, not two independent rare ones
        u32 used = 0;
        for (size_t i = 0; i < wc.size(); i++) if (o1 >> i & 1) {
            double pi = varPrior(i, false);
            size_t best = wc.size();
            for (size_t j = 0; j < wc.size(); j++) if ((o2 >> j & 1) && !(used >> j & 1) && wc[i].snv == wc[j].snv &&
                                                         wc[i].start < wc[j].end && wc[j].start < wc[i].end) { best = j; break; }
            if (best < wc.size()) { used |= 1u << best; p += std::max(pi, varPrior(best, false)) + C.P.priCoHet; }
            else p += pi;
        }
        for (size_t j = 0; j < wc.size(); j++) if ((o2 >> j & 1) && !(used >> j & 1)) p += varPrior(j, false);
        (void)u;
        return p;
    }
};

// two-sided Fisher exact test on a 2x2 table, phred-scaled p-value
static double fisherPhred(int a, int b, int c, int d) {
    int n = a + b + c + d;
    if (n == 0) return 0;
    auto lf = [](int x) { return lgamma(x + 1.0); };
    double base = lf(a + b) + lf(c + d) + lf(a + c) + lf(b + d) - lf(n);
    auto lp = [&](int aa) { int bb = a + b - aa, cc = a + c - aa, dd = d - a + aa; return base - lf(aa) - lf(bb) - lf(cc) - lf(dd); };
    double p0 = lp(a), sum = 0;
    int lo = std::max(0, a - d), hi = std::min(a + b, a + c);
    for (int x = lo; x <= hi; x++) { double l = lp(x); if (l <= p0 + 1e-7) sum += exp(l); }
    if (sum > 1) sum = 1;
    if (sum < 1e-30) sum = 1e-30;
    return -10.0 * log10(sum);
}

// two-sided binomial tail, phred-scaled: is k of n unusual for success probability p
static double binomTwoSidedPhred(int k, int n, double p) {
    if (n <= 0) return 0;
    auto lpmf = [&](int x) { return lgamma(n + 1.0) - lgamma(x + 1.0) - lgamma(n - x + 1.0) + x * log(p) + (n - x) * log(1 - p); };
    double p0 = lpmf(k), sum = 0;
    for (int x = 0; x <= n; x++) { double l = lpmf(x); if (l <= p0 + 1e-7) sum += exp(l); }
    if (sum > 1) sum = 1;
    if (sum < 1e-30) sum = 1e-30;
    return -10.0 * log10(sum);
}

// mode 0: plain; 1: plain + record per-read alleles of het SNVs (phasing input); 2: use read phases
static void genotypeWindow(const Ctx& C, Work& W, std::vector<Cand>& wc, int ws, int we,
                           const std::vector<int>& readIdx, std::vector<Call>& calls, int winId, int mode) {
    const Params& P = C.P;
    int k = (int)wc.size();
    int a = std::max(0, ws - P.flank), b = std::min(C.L, we + P.flank);
    W.segs.clear(); W.cache.clear(); W.capv.clear();
    size_t nIdx = readIdx.size(); double step = nIdx > (size_t)P.maxReads ? (double)nIdx / P.maxReads : 1.0;
    for (double x = 0; (size_t)x < nIdx; x += step) {
        Seg s;
        if (extractSeg(C, W, W.reads[readIdx[(size_t)x]], a, b, ws, we, s)) W.segs.push_back(s);
    }
    int nr = (int)W.segs.size();
    if (nr == 0) return;
    W.usePhase = false;
    if (mode == 2) {
        // phases are only comparable inside one block: use the block most reads belong to
        W.segPh.assign(nr, 0);
        int bestB = -1, bestN = 0;
        for (int r = 0; r < nr; r++) {
            int ri = W.segs[r].ridx;
            if (W.phScore[ri] == 0) continue;
            int bl = W.phBlock[ri], n = 0;
            for (int q = 0; q < nr; q++) { int qi = W.segs[q].ridx; if (W.phScore[qi] != 0 && W.phBlock[qi] == bl) n++; }
            if (n > bestN) { bestN = n; bestB = bl; }
            if (n * 2 > nr) break;
        }
        int nA = 0, nB = 0;
        for (int r = 0; r < nr; r++) {
            int ri = W.segs[r].ridx;
            if (W.phScore[ri] != 0 && W.phBlock[ri] == bestB) { W.segPh[r] = W.phScore[ri] > 0 ? 1 : -1; if (W.phScore[ri] > 0) nA++; else nB++; }
        }
        W.usePhase = nA >= 2 && nB >= 2;
    }
    WinEval E(C, W, wc, a, b);
    // pool: reference + single-candidate haplotypes
    E.eval(0);
    // W.eff now describes the reference haplotype: repeat-context prior for sliding indels
    for (int c = 0; c < k; c++) {
        Cand& v = wc[c];
        v.priBoost = 0; v.ctx = 1;
        if (v.snv) continue;
        int slide = v.end - 1 - (v.pos + v.dlen);
        int idx = v.pos - a;
        if (slide >= 1 && idx >= 0 && idx < (int)W.hp.size()) v.ctx = W.hp[idx];
        if (slide >= 2 && idx >= 0 && idx < (int)W.effRaw.size()) {
            int e = std::min(W.effRaw[idx], 20);
            v.priBoost = std::min(P.priBoostMax, P.priBoostScale * (P.ilCost[1] - P.ilCost[e]) / 10.0);
        }
    }
    for (int c = 0; c < k; c++) E.eval(1u << c);
    // costs become relative to each read's best pool haplotype, capped by MAPQ
    W.cmin.assign(nr, INF);
    for (auto& kv : W.cache) for (int r = 0; r < nr; r++) W.cmin[r] = std::min(W.cmin[r], kv.second[r]);
    W.capv.resize(nr);
    for (int r = 0; r < nr; r++) W.capv[r] = std::min(W.segs[r].mq * 10, P.capMax);
    // mate pairs inside the window
    W.mate.assign(nr, -1);
    if (P.platform == 0) {
        W.nameIdx.clear();
        for (int r = 0; r < nr; r++) W.nameIdx.push_back({W.segs[r].nh, r});
        std::sort(W.nameIdx.begin(), W.nameIdx.end());
        for (int r = 0; r + 1 < nr; r++)
            if (W.nameIdx[r].first == W.nameIdx[r + 1].first) { W.mate[W.nameIdx[r + 1].second] = W.nameIdx[r].second; r++; }
    }
    for (auto& kv : W.cache) {
        for (int r = 0; r < nr; r++) { int c = kv.second[r] - W.cmin[r]; kv.second[r] = c > W.capv[r] ? W.capv[r] : c; }
        E.mergeMates(kv.second);
    }
    u32 m1 = 0, m2 = 0;
    double bestLL = E.pairLL(0, 0);
    // rank candidates by the support of their single-variant haplotype
    std::vector<std::pair<double, int>> rank;
    for (int c = 0; c < k; c++) {
        u32 x = 1u << c;
        double g = std::max(E.pairLL(0, x), E.pairLL(x, x)) - bestLL;
        rank.push_back({-g, c});
    }
    std::sort(rank.begin(), rank.end());
    // exhaustive search over all compatible haplotypes built from the top candidates
    {
        int ne = std::min(k, P.maxExh);
        if (nr > 90 && ne > 4) ne = 4;
        if (nr > 130 && ne > 3) ne = 3;
        std::vector<u32> haps;
        for (u32 sub = 0; sub < (1u << ne); sub++) {
            u32 m = 0;
            for (int i = 0; i < ne; i++) if (sub >> i & 1) m |= 1u << rank[i].second;
            if (E.compatible(m)) haps.push_back(m);
        }
        for (size_t i = 0; i < haps.size(); i++) for (size_t j = i; j < haps.size(); j++) {
            double ll = E.pairLL(haps[i], haps[j]) + E.prior(haps[i], haps[j]);
            if (ll > bestLL + 1e-9) { bestLL = ll; m1 = haps[i]; m2 = haps[j]; }
        }
    }
    if (k > 3) {
        // greedy single-candidate state changes for the remaining candidates
        for (int round = 0; round < 6; round++) {
            u32 b1 = m1, b2 = m2; double bl = bestLL;
            for (int c = 0; c < k; c++) {
                u32 bit = 1u << c;
                for (int st = 0; st < 4; st++) {
                    u32 x = (m1 & ~bit) | ((st & 1) ? bit : 0), y = (m2 & ~bit) | ((st & 2) ? bit : 0);
                    if (x == m1 && y == m2) continue;
                    if (m1 == m2 && st == 2) continue;   // symmetric to st == 1
                    if (!E.compatible(x) || !E.compatible(y)) continue;
                    double ll = E.pairLL(x, y) + E.prior(x, y);
                    if (ll > bl + 1e-9) { bl = ll; b1 = x; b2 = y; }
                }
            }
            if (b1 == m1 && b2 == m2) break;
            m1 = b1; m2 = b2; bestLL = bl;
        }
    }
    if (C.dbgWin >= ws - 5 && C.dbgWin <= we + 5) {
        std::lock_guard<std::mutex> g(const_cast<Ctx&>(C).dbgMu);
        fprintf(stderr, "window %d-%d k=%d nr=%d best m1=%x m2=%x LL=%.2f (ref LL %.2f)\n", ws, we, k, nr, m1, m2, bestLL, E.pairLL(0, 0));
        for (int c = 0; c < k; c++) for (int d = c + 1; d < k; d++) {
            u32 x = 1u << c, y = 1u << d;
            fprintf(stderr, "  pair %d/%d LL %.2f prior %.2f\n", c, d, E.pairLL(x, y), E.prior(x, y));
        }
        for (int c = 0; c < k; c++) {
            std::string alt; for (char ch : wc[c].ins) alt.push_back("ACGTN"[(int)ch]);
            u32 x = 1u << c;
            fprintf(stderr, "  cand %d pos %d dlen %d ins %s count %d dp %d boost %.2f het %.2f hom %.2f\n", c, wc[c].pos + 1, wc[c].dlen, alt.c_str(), wc[c].count, wc[c].dp, wc[c].priBoost,
                    E.pairLL(0, x) + E.prior(0, x), E.pairLL(x, x) + E.prior(x, x));
        }
    }
    if ((m1 | m2) == 0) return;
    // allele-balance likelihood ratio for the heterozygous pair
    double ab = 0, abF = 0.5;   // abF: best-fitting fraction of haplotype m1
    if (m1 != m2) {
        const std::vector<int>& x = E.eval(m1); const std::vector<int>& y = E.eval(m2);
        static const double fs[] = {0.03, 0.06, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.94, 0.97};
        const int NF = sizeof(fs) / sizeof(fs[0]);
        double acc[32]; for (int f = 0; f < NF; f++) acc[f] = 0;
        for (int r = 0; r < nr; r++) {
            int mn = std::min(x[r], y[r]);
            if (x[r] == y[r]) continue;
            double p1 = pow(10.0, -(x[r] - mn) / 100.0), p2 = pow(10.0, -(y[r] - mn) / 100.0);
            for (int f = 0; f < NF; f++) acc[f] += log10(fs[f] * p1 + (1 - fs[f]) * p2);
        }
        double mx = -1e300; for (int f = 0; f < NF; f++) if (acc[f] > mx) { mx = acc[f]; abF = fs[f]; }
        ab = mx - acc[10];
    }
    for (int c = 0; c < k; c++) {
        u32 bit = 1u << c;
        if (!((m1 | m2) & bit)) continue;
        const Cand& v = wc[c];
        Call cl;
        cl.pos = v.pos; cl.dlen = v.dlen; cl.ins = v.ins; cl.snv = v.snv;
        bool hom = (m1 & m2 & bit) != 0;
        cl.gt = hom ? 2 : 1;
        cl.hap = ((m1 & bit) ? 1 : 0) | ((m2 & bit) ? 2 : 0);
        u32 x = m1 & ~bit, y = m2 & ~bit;
        double llw = E.pairLL(x, y) + E.prior(x, y);
        cl.qual = 10.0 * (bestLL - llw);
        // genotype quality: against the other zygosity
        {
            u32 gx, gy;
            if (hom) { gx = m1; gy = m2 & ~bit; } else { gx = m1 | bit; gy = m2 | bit; }
            double llo = -1e300;
            if (E.compatible(gx) && E.compatible(gy)) llo = E.pairLL(gx, gy) + E.prior(gx, gy);
            cl.gq = std::min(999.0, 10.0 * (bestLL - llo));
        }
        cl.ab = hom ? 0 : ab;
        cl.abF = hom ? 1.0 : ((m1 & bit) ? abF : 1.0 - abF);
        u32 hw = (m1 & bit) ? m1 : m2;
        const std::vector<int>& cw = E.eval(hw); const std::vector<int>& co = E.eval(hw & ~bit);
        cl.adRef = cl.adAlt = cl.altF = cl.altR = cl.refF = cl.refR = 0; double mqs = 0, mqr = 0;
        // a read far from every haplotype with the variant sits at its cost cap for cw and co alike;
        // the reference-vs-single-variant comparison still tells that it does not carry the variant
        const std::vector<int>& c0 = E.eval(0); const std::vector<int>& c1 = E.eval(bit);
        for (int r = 0; r < nr; r++) {
            int d = co[r] - cw[r];
            if (d >= 30) { cl.adAlt++; mqs += W.segs[r].mq; if (W.segs[r].rev) cl.altR++; else cl.altF++; }
            else if (d <= -30 || c1[r] - c0[r] >= 30) { cl.adRef++; mqr += W.segs[r].mq; if (W.segs[r].rev) cl.refR++; else cl.refF++; }
        }
        cl.mqRef = cl.adRef ? mqr / cl.adRef : 0;
        if (W.usePhase) {
            int altA = 0, altB = 0, refA = 0, refB = 0;
            for (int r = 0; r < nr; r++) {
                int ph = W.segPh[r];
                if (ph == 0) continue;
                int d = co[r] - cw[r];
                if (d >= 30) { if (ph > 0) altA++; else altB++; }
                else if (d <= -30 || c1[r] - c0[r] >= 30) { if (ph > 0) refA++; else refB++; }
            }
            int tot = altA + altB;
            if (tot >= 6) cl.hapMinor = (double)std::min(altA, altB) / tot;
            int altH = std::max(altA, altB), refH = altA >= altB ? refA : refB;
            cl.phaseOK = !hom && altH >= 3 && (tot - altH) * 5 <= tot && altH * 10 >= 6 * (altH + refH);
        }
        cl.fs = fisherPhred(cl.refF, cl.refR, cl.altF, cl.altR);
        {
            int nf = 0; for (int r = 0; r < nr; r++) if (!W.segs[r].rev) nf++;
            double pf = std::min(0.8, std::max(0.2, (double)nf / nr));
            cl.sba = binomTwoSidedPhred(cl.altF, cl.adAlt, pf);
        }
        cl.mqAlt = cl.adAlt ? mqs / cl.adAlt : 0;
        cl.nr = nr; cl.k = k; cl.count = v.count; cl.dp = v.dp; cl.win = winId; cl.ctx = v.ctx;
        if (mode == 1 && v.snv && !hom) {
            cl.obsStart = (int)W.obsFlat.size();
            for (int r = 0; r < nr; r++) {
                int d = co[r] - cw[r];
                if (d >= 30) W.obsFlat.push_back({W.segs[r].ridx, 1});
                else if (d <= -30) W.obsFlat.push_back({W.segs[r].ridx, -1});
            }
            cl.obsN = (int)W.obsFlat.size() - cl.obsStart;
        }
        calls.push_back(cl);
    }
}

// ---------------------------------------------------------------- chunk driver
struct IObs { int pos, dlen; u32 off, len; };

static bool passFilters(const Params& P, const Call& c, bool skipAB = false) {
    if (c.adAlt < 1) return false;
    if (c.qual < (c.snv ? P.minQualSnv : P.minQualInd)) return false;
    if (c.gt == 1 && !c.phaseOK && !skipAB) {
        // heterozygous call whose reads fit a skewed mixture much better than 50/50; the limits are
        // tuned at ~35 informative reads and grow with depth (allele fractions are over-dispersed)
        double sc = std::max(1.0, (c.adRef + c.adAlt) / 35.0);
        if (c.abF < 0.5 && c.ab > sc * (c.snv ? P.abMaxSnv : P.abMaxInd)) return false;
        if (c.snv && c.abF <= 0.2 && c.ab > sc * P.abMaxLow) return false;
        if (c.abF > 0.5 && c.ab > sc * P.abMaxHigh) return false;
    }
    // phased long reads: a het allele must sit on one haplotype; errors are spread over both
    if (c.gt == 1 && c.snv && c.hapMinor >= P.hapMinorMax) return false;
    if (P.platform == 2 && c.gt == 1 && c.hapMinor < 0 && !c.phaseOK && !skipAB) {
        // ONT het without phase support: be strict about strand and allele fraction
        if (c.sba >= 20 || c.fs >= 30) return false;
        if (c.snv && c.abF <= 0.25) return false;
        if (!c.snv && c.qual < 40) return false;
    }
    if (c.mqAlt < P.minMqAlt) return false;
    // alt reads map clearly worse than the reads supporting the other haplotype: paralog signal
    if (c.gt == 1 && c.adRef >= 3 && c.mqAlt < 30 && c.mqRef - c.mqAlt >= 15) return false;
    if (c.snv) {
        // strand artefacts: alt reads on one strand only, mostly low quality / clipped support
        if (c.sba >= P.sbaMax) return false;
        if (c.sba >= P.sbaMax2 && c.count < 0.7 * c.adAlt) return false;
    } else {
        if (c.sba >= P.sbaMaxInd) return false;
        if (c.ctx >= P.maxIndelCtx) return false;   // platform cannot resolve indels in repeats this long
    }
    return true;
}

static void processChunk(Ctx& C, int cs, int ce, Bgzf& bz, Work& W, std::string& out) {
    const Params& P = C.P;
    const int MARGIN = P.platform == 0 ? 600 : 5000;
    int lo = std::max(0, cs - MARGIN), hi = std::min(C.L, ce + MARGIN);
    for (int keepEvery = 1; !loadReads(C, bz, lo, hi, W, keepEvery) && keepEvery < (1 << 20); keepEvery *= 2) {}
    if (W.reads.empty()) return;
    int span = hi - lo;
    W.cnt.assign((size_t)span * 4, 0); W.dp.assign(span, 0);
    std::vector<IObs> obs; std::string insArena;
    std::string tmp;
    for (const Read& r : W.reads) {
        const u32* cg = W.cig.data() + r.cigOff;
        const u8* sq = W.seq.data() + r.seqOff; const u8* ql = W.qual.data() + r.seqOff;
        int refPos = r.pos, ri = 0;
        int rlo = 0, rhi = (int)r.len;
        if (P.endSkip) { rlo = P.endSkip; rhi = (int)r.len - P.endSkip; }
        int mrun = 0;   // aligned bases immediately left of the current operation
        for (u32 k = 0; k < r.nCig; k++) {
            int op = cg[k] & 15, l = (int)(cg[k] >> 4);
            if (op == 0 || op == 7 || op == 8) {
                int s0 = std::max(refPos, lo), e0 = std::min(refPos + l, hi);
                for (int p = s0; p < e0; p++) {
                    int i = ri + (p - refPos);
                    W.dp[p - lo]++;
                    if (ql[i] >= P.minBQ && sq[i] < 4 && i >= rlo && i < rhi) W.cnt[(size_t)(p - lo) * 4 + sq[i]]++;
                }
                refPos += l; ri += l; mrun += l;
            } else if (op == 1) {
                if (refPos > lo && refPos < hi && l <= P.maxIndel && ri >= rlo && ri + l <= rhi) {
                    // left-shift while the alignment stays equivalent for this read
                    int t = 0;
                    while (t < mrun && refPos - 1 - t > lo && sq[ri - 1 - t] == sq[ri + l - 1 - t] && sq[ri - 1 - t] == C.ref[refPos - 1 - t]) t++;
                    bool ok = true;
                    for (int x = 0; x < l; x++) if (sq[ri - t + x] > 3) ok = false;
                    if (ok) {
                        obs.push_back({refPos - t, 0, (u32)insArena.size(), (u32)l});
                        insArena.append((const char*)sq + ri - t, l);
                    }
                }
                ri += l; mrun = 0;
            } else if (op == 2) {
                int s0 = std::max(refPos, lo), e0 = std::min(refPos + l, hi);
                for (int p = s0; p < e0; p++) W.dp[p - lo]++;
                if (refPos > lo && refPos + l < hi && l <= P.maxIndel && ri >= rlo && ri <= rhi) {
                    int t = 0;
                    while (t < mrun && refPos - 1 - t > lo && C.ref[refPos - 1 - t] == C.ref[refPos + l - 1 - t] && sq[ri - 1 - t] == C.ref[refPos - 1 - t]) t++;
                    obs.push_back({refPos - t, l, 0, 0});
                }
                refPos += l; mrun = 0;
            } else if (op == 3) { refPos += l; mrun = 0; }
            else if (op == 4) { ri += l; mrun = 0; }
            if (refPos >= hi) break;
        }
        if (P.clipCands && r.mq >= 20) {
            int cp, cd; 
            if (r.clipL >= 12 && r.pos > lo + 60 && r.pos < hi - 60 &&
                clipIndel(C.ref, C.L, sq, r.clipL, r.pos, false, P.maxIndel, cp, cd, tmp) && cp > lo && cp + cd < hi) {
                obs.push_back({cp, cd, (u32)insArena.size(), (u32)tmp.size()}); insArena += tmp;
            }
            if (r.clipR >= 12 && r.end > lo + 60 && r.end < hi - 60 &&
                clipIndel(C.ref, C.L, sq + r.len - r.clipR, r.clipR, r.end, true, P.maxIndel, cp, cd, tmp) && cp > lo && cp + cd < hi) {
                obs.push_back({cp, cd, (u32)insArena.size(), (u32)tmp.size()}); insArena += tmp;
            }
        }
    }
    // candidates
    std::vector<Cand> cands;
    for (int p = lo; p < hi; p++) {
        u8 rb = C.ref[p]; if (rb > 3) continue;
        const u32* c = &W.cnt[(size_t)(p - lo) * 4];
        u32 d = W.dp[p - lo];
        for (int b = 0; b < 4; b++) {
            if (b == rb) continue;
            if ((int)c[b] >= P.snvMinCount && c[b] >= P.snvMinFrac * d) {
                Cand cd; cd.pos = p; cd.dlen = 1; cd.ins.assign(1, (char)b); cd.count = (int)c[b]; cd.dp = (int)d;
                cd.start = p; cd.end = p + 1; cd.snv = true;
                cands.push_back(cd);
            }
        }
    }
    std::sort(obs.begin(), obs.end(), [&](const IObs& x, const IObs& y) {
        if (x.pos != y.pos) return x.pos < y.pos;
        if (x.dlen != y.dlen) return x.dlen < y.dlen;
        if (x.len != y.len) return x.len < y.len;
        return memcmp(insArena.data() + x.off, insArena.data() + y.off, x.len) < 0;
    });
    for (size_t i = 0; i < obs.size();) {
        size_t j = i + 1;
        while (j < obs.size() && obs[j].pos == obs[i].pos && obs[j].dlen == obs[i].dlen && obs[j].len == obs[i].len &&
               memcmp(insArena.data() + obs[j].off, insArena.data() + obs[i].off, obs[i].len) == 0) j++;
        int n = (int)(j - i); int p = obs[i].pos;
        u32 d = W.dp[p - lo]; if (p > lo) d = std::max(d, W.dp[p - 1 - lo]);
        int minc = (d <= (u32)P.lowDp) ? P.indMinCountLow : P.indMinCount;
        if (n >= minc && n >= P.indMinFrac * d && p >= 1) {
            Cand cd; cd.pos = p; cd.dlen = obs[i].dlen; cd.ins.assign(insArena.data() + obs[i].off, obs[i].len);
            cd.count = n; cd.dp = (int)d; cd.snv = false;
            cd.start = p - 1; cd.end = rightExtent(C.ref, C.L, p, cd.dlen, cd.ins) + 1;
            bool hasN = false;
            for (int q = p - 1; q < std::min(C.L, p + cd.dlen + 1); q++) if (C.ref[q] > 3) hasN = true;
            if (!hasN) cands.push_back(cd);
        }
        i = j;
    }
    if (cands.empty()) return;
    std::sort(cands.begin(), cands.end(), [](const Cand& x, const Cand& y) {
        if (x.start != y.start) return x.start < y.start;
        if (x.pos != y.pos) return x.pos < y.pos;
        if (x.dlen != y.dlen) return x.dlen < y.dlen;
        return x.ins < y.ins;
    });
    // windows
    struct Win { int s, e; size_t c0, c1; };
    std::vector<Win> wins;
    for (size_t i = 0; i < cands.size(); i++) {
        if (!wins.empty()) {
            Win& w = wins.back();
            if (cands[i].start <= w.e + P.mergeDist && (i - w.c0) < 12 && (w.e - w.s) < 250) {
                w.e = std::max(w.e, cands[i].end); w.c1 = i + 1; continue;
            }
        }
        wins.push_back({cands[i].start, cands[i].end, i, i + 1});
    }
    // reads per window
    if (W.winReads.size() < wins.size()) W.winReads.resize(wins.size());
    for (size_t i = 0; i < wins.size(); i++) W.winReads[i].clear();
    {
        // windows are sorted by start; ends are not strictly monotone, use a moving lower bound
        size_t w0 = 0;
        for (size_t ri = 0; ri < W.reads.size(); ri++) {
            const Read& r = W.reads[ri];
            while (w0 < wins.size() && wins[w0].e + 300 < r.pos) w0++;
            for (size_t w = w0; w < wins.size() && wins[w].s < r.end + 1; w++)
                if (wins[w].e + 1 > r.pos) W.winReads[w].push_back((int)ri);
        }
    }
    std::vector<Call> calls;
    std::vector<Cand> wc;
    auto runPass = [&](int mode, bool all) {
        calls.clear();
        W.cur.resize(W.reads.size());
        for (size_t i = 0; i < W.reads.size(); i++) W.cur[i] = {0, W.reads[i].pos, 0, -1};
        for (size_t w = 0; w < wins.size(); w++) {
            // only windows that can produce a call inside [cs, ce) (all windows when collecting phasing input)
            bool any = all;
            for (size_t i = wins[w].c0; i < wins[w].c1 && !any; i++) if (cands[i].pos >= cs && cands[i].pos < ce) any = true;
            if (!any) continue;
            wc.assign(cands.begin() + wins[w].c0, cands.begin() + wins[w].c1);
            std::sort(wc.begin(), wc.end(), [](const Cand& x, const Cand& y) {
                if (x.pos != y.pos) return x.pos < y.pos;
                if (x.dlen != y.dlen) return x.dlen < y.dlen;
                return x.ins < y.ins;
            });
            genotypeWindow(C, W, wc, wins[w].s, wins[w].e, W.winReads[w], calls, (int)w, mode);
        }
    };
    if (P.platform == 0 || !P.phasing) runPass(0, false);
    else {
        // long reads: pass 1 finds confident het SNVs, reads are phased greedily along the chunk,
        // pass 2 genotypes every window again with phase-aware likelihoods
        W.obsFlat.clear();
        runPass(1, true);
        W.phScore.assign(W.reads.size(), 0); W.phBlock.assign(W.reads.size(), -1);
        std::vector<const Call*> hets;
        for (const Call& c : calls)
            if (c.snv && c.gt == 1 && c.obsN >= 6 && c.adAlt >= 3 && c.qual >= P.phaseMinQual && c.sba < 13 && passFilters(P, c, true)) hets.push_back(&c);
        std::sort(hets.begin(), hets.end(), [](const Call* x, const Call* y) { return x->pos < y->pos; });
        {
            // keep a site only if its alleles are (anti-)correlated with a neighbouring site over the
            // reads they share: a real het pair is, a systematic error is not
            std::vector<const Call*> good;
            int nh = (int)hets.size();
            for (int i = 0; i < nh; i++) {
                bool ok = false;
                for (int j = std::max(0, i - 3); j <= std::min(nh - 1, i + 3) && !ok; j++) {
                    if (j == i) continue;
                    const Call* x = hets[i]; const Call* y = hets[j];
                    int a0 = x->obsStart, a1 = a0 + x->obsN, b0 = y->obsStart, b1 = b0 + y->obsN, n = 0, cc = 0, inter = 0, uni = 0;
                    while (a0 < a1 && b0 < b1) {
                        int ra = W.obsFlat[a0].first, rb = W.obsFlat[b0].first;
                        if (ra < rb) a0++; else if (rb < ra) b0++;
                        else {
                            int u = W.obsFlat[a0].second, v = W.obsFlat[b0].second;
                            n++; cc += u * v;
                            if (u > 0 && v > 0) inter++;
                            if (u > 0 || v > 0) uni++;
                            a0++; b0++;
                        }
                    }
                    // cis: the same reads carry both alt alleles; trans: every read carries exactly one
                    if (inter >= 3 && inter * 10 >= uni * 6) ok = true;
                    if (n >= 6 && cc * 4 <= -3 * n) ok = true;
                }
                if (ok) good.push_back(hets[i]);
            }
            hets.swap(good);
        }
        int block = 0;
        for (const Call* c : hets) {
            int vote = 0, np = 0;
            for (int i = c->obsStart; i < c->obsStart + c->obsN; i++) {
                int sc = W.phScore[W.obsFlat[i].first];
                if (sc != 0) { np++; vote += (sc > 0 ? 1 : -1) * W.obsFlat[i].second; }
            }
            int o;
            if (np == 0) { block++; o = 1; }
            else {
                if (std::abs(vote) * 10 < np * 6 || vote == 0) continue;   // inconsistent with the phased reads: skip site
                o = vote > 0 ? 1 : -1;
            }
            for (int i = c->obsStart; i < c->obsStart + c->obsN; i++) {
                int ri = W.obsFlat[i].first;
                if (W.phBlock[ri] < 0) W.phBlock[ri] = block;
                W.phScore[ri] += o * W.obsFlat[i].second;
            }
        }
        if (C.dbg) {
            // development aid: simulated reads carry their haplotype in the first name character
            long agree = 0, dis = 0, un = 0;
            for (size_t i = 0; i < W.reads.size(); i++) {
                int t = W.reads[i].dbgHap;
                if (W.phScore[i] == 0) { un++; continue; }
                if ((W.phScore[i] > 0) == (t == 0)) agree++; else dis++;
            }
            std::lock_guard<std::mutex> g(C.dbgMu);
            fprintf(stderr, "chunk %d: hets %zu blocks %d phased agree/disagree %ld/%ld unphased %ld\n", cs, hets.size(), block, agree, dis, un);
        }
        runPass(2, false);
    }
    // output
    std::vector<Call*> keep;
    for (Call& c : calls) {
        if (c.pos < cs || c.pos >= ce) continue;
        bool pass = passFilters(P, c);
        if (C.dbg) {
            std::lock_guard<std::mutex> g(C.dbgMu);
            std::string alt; for (char ch : c.ins) alt.push_back("ACGTN"[(int)ch]);
            fprintf(C.dbg, "%d\t%d\t%s\t%d\t%d\t%.1f\t%.2f\t%.1f\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.1f\t%.2f\t%.1f\t%d\t%d\t%.1f\t%d\n", c.pos, c.dlen, alt.empty() ? "-" : alt.c_str(),
                    (int)c.snv, c.gt, c.qual, c.ab, c.gq, c.adRef, c.adAlt, c.altF, c.altR, c.nr, c.k, c.count, c.dp, c.mqAlt, c.abF, c.fs, c.refF, c.refR, c.sba, (int)pass);
        }
        if (pass) keep.push_back(&c);
        if (pass && c.gt == 1 && c.abF >= 0.8 && c.ab > P.abHomConv * std::max(1.0, (c.adRef + c.adAlt) / 35.0)) { c.gt = 2; c.hap = 3; }
    }
    auto vpos = [](const Call* c) { return c->snv ? c->pos + 1 : c->pos; };  // 1-based VCF POS
    std::stable_sort(keep.begin(), keep.end(), [&](const Call* x, const Call* y) { return vpos(x) < vpos(y); });
    auto vref = [&](const Call* c) { return c->snv ? C.refRaw.substr(c->pos, 1) : C.refRaw.substr(c->pos - 1, c->dlen + 1); };
    auto valt = [&](const Call* c) {
        std::string s; if (!c->snv) s.push_back(C.refRaw[c->pos - 1]);
        for (char ch : c->ins) s.push_back("ACGTN"[(int)ch]);
        return s;
    };
    char line[256];
    for (size_t i = 0; i < keep.size(); i++) {
        const Call* c = keep[i];
        std::string ref = vref(c), alt = valt(c), gt = c->gt == 2 ? "1/1" : "0/1";
        double q = c->qual;
        if (i + 1 < keep.size() && vpos(keep[i + 1]) == vpos(c) && keep[i + 1]->win == c->win &&
            c->gt == 1 && keep[i + 1]->gt == 1 && keep[i + 1]->hap != c->hap) {
            const Call* d = keep[i + 1];
            std::string r2 = vref(d), a2 = valt(d);
            std::string R = ref.size() >= r2.size() ? ref : r2;
            alt += R.substr(ref.size()); a2 += R.substr(r2.size());
            ref = R; alt += "," + a2; gt = "1/2"; q = std::min(q, d->qual);
            i++;
        }
        snprintf(line, sizeof line, "\t%.1f\tPASS\tDP=%d;NREF=%d;NALT=%d\tGT:GQ\t%s:%d\n", q, c->nr, c->adRef, c->adAlt, gt.c_str(),
                 (int)std::max(0.0, std::min(99.0, c->gq)));
        out += "chr20\t"; out += std::to_string(vpos(c)); out += "\t.\t"; out += ref; out += "\t"; out += alt; out += line;
    }
}

// build a linear index by scanning the BAM once (fallback when the .bai is unusable)
static void scanIndex(Ctx& C, Bgzf& bz, u64 first) {
    C.lin.assign((size_t)(C.L >> 14) + 1, 0);
    if (!bz.seek(first)) return;
    u8 b4[4]; std::vector<u8> rec;
    for (;;) {
        u64 v = bz.tell();
        if (!bz.read(b4, 4)) break;
        u32 bs = ld32(b4);
        if (bs < 32 || bs > (1u << 30)) break;
        rec.resize(bs);
        if (!bz.read(rec.data(), bs)) break;
        const u8* r = rec.data();
        int tid = (int)ld32(r), pos = (int)ld32(r + 4);
        if (tid != C.tid || pos < 0) continue;
        int lname = r[8]; u32 ncig = ld16(r + 12);
        const u8* cp = r + 32 + lname; int end = pos;
        for (u32 i = 0; i < ncig; i++) { u32 c = ld32(cp + 4 * (size_t)i); int op = c & 15; if (op == 0 || op == 2 || op == 3 || op == 7 || op == 8) end += (int)(c >> 4); }
        if (end <= pos) end = pos + 1;
        for (int w = pos >> 14; w <= (end - 1) >> 14 && w < (int)C.lin.size(); w++) if (C.lin[w] == 0) C.lin[w] = v;
    }
}

int main(int argc, char** argv) {
    if (argc < 5) { fprintf(stderr, "usage: hapsieve <reads.bam> <ref.fa> <out.vcf> <threads> [--debug file] [--platform n]\n"); return 2; }
    Ctx C;
    C.bamPath = argv[1];
    int threads = std::max(1, atoi(argv[4]));
    int forcePlat = -1; bool noBai = false, noPhase = false, noClipCands = false; int chunkOpt = 0; size_t maxBases = 0;
    for (int i = 5; i < argc; i++) {
        if (!strcmp(argv[i], "--debug") && i + 1 < argc) C.dbg = fopen(argv[++i], "w");
        else if (!strcmp(argv[i], "--platform") && i + 1 < argc) forcePlat = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--nobai")) noBai = true;
        else if (!strcmp(argv[i], "--nophase")) noPhase = true;
        else if (!strcmp(argv[i], "--noclipcands")) noClipCands = true;
        else if (!strcmp(argv[i], "--chunk") && i + 1 < argc) chunkOpt = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--win") && i + 1 < argc) C.dbgWin = atoi(argv[++i]) - 1;
        else if (!strcmp(argv[i], "--maxbases") && i + 1 < argc) maxBases = strtoull(argv[++i], nullptr, 10);
    }
    std::string name;
    if (!loadFasta(argv[2], "chr20", name, C.refRaw)) { fprintf(stderr, "hapsieve: cannot read reference\n"); return 1; }
    C.L = (int)C.refRaw.size();
    C.ref.resize(C.L);
    for (int i = 0; i < C.L; i++) { char c = C.refRaw[i]; C.ref[i] = c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4; }
    BamHeader H;
    {
        Bgzf bz;
        if (!bz.open(argv[1]) || !readBamHeader(bz, H)) { fprintf(stderr, "hapsieve: cannot read BAM header\n"); return 1; }
        for (size_t i = 0; i < H.names.size(); i++) if (H.names[i] == name) C.tid = (int)i;
        if (C.tid < 0) for (size_t i = 0; i < H.names.size(); i++) if (H.names[i] == "chr20") C.tid = (int)i;
        if (C.tid < 0) { fprintf(stderr, "hapsieve: contig %s not in BAM header\n", name.c_str()); return 1; }
        int plat = forcePlat >= 0 ? forcePlat : platformFromHeader(H.text);
        C.P.init(plat);
        if (maxBases) C.P.maxChunkBases = maxBases;
        if (noPhase) C.P.phasing = false;
        if (noClipCands) C.P.clipCands = false;
        if (chunkOpt >= 1000) C.P.chunk = chunkOpt;
        bool ok = !noBai && loadBaiLinear(C.bamPath + ".bai", C.tid, C.lin);
        if (!ok) {
            std::string alt = C.bamPath; size_t p = alt.rfind(".bam");
            if (p != std::string::npos) { alt = alt.substr(0, p) + ".bai"; ok = !noBai && loadBaiLinear(alt, C.tid, C.lin); }
        }
        if (!ok) { fprintf(stderr, "hapsieve: no usable .bai, scanning BAM\n"); scanIndex(C, bz, H.firstRec); }
    }
    for (int d = 0; d < 1024; d++) C.lt[d] = log10(0.5 * (1.0 + pow(10.0, -d / 100.0)));
    for (int d = -1023; d <= 1023; d++) C.ltp[d + 1023] = log10((1.0 - C.P.phaseEps) + C.P.phaseEps * pow(10.0, -d / 100.0));
    int CH = C.P.chunk;
    int nch = (C.L + CH - 1) / CH;
    std::vector<std::string> outs(nch);
    std::atomic<int> next(0);
    std::atomic<bool> fail(false);
    auto worker = [&]() {
        Bgzf bz; if (!bz.open(argv[1])) { fail = true; return; }
        Work W;
        for (;;) {
            int i = next.fetch_add(1);
            if (i >= nch) break;
            try {
                processChunk(C, i * CH, std::min(C.L, (i + 1) * CH), bz, W, outs[i]);
            } catch (const std::exception& e) {
                // never lose the whole run to one pathological chunk (e.g. out of memory): drop its calls
                fprintf(stderr, "hapsieve: chunk %d skipped: %s\n", i, e.what());
                outs[i].clear();
                W = Work();
            }
        }
    };
    std::vector<std::thread> th;
    for (int t = 0; t < threads; t++) th.emplace_back(worker);
    for (auto& t : th) t.join();
    if (fail) { fprintf(stderr, "hapsieve: cannot open BAM in worker\n"); return 1; }
    FILE* fo = fopen(argv[3], "w");
    if (!fo) { fprintf(stderr, "hapsieve: cannot write %s\n", argv[3]); return 1; }
    fprintf(fo, "##fileformat=VCFv4.2\n##source=HapSieve-0.1.0\n##contig=<ID=chr20,length=%d>\n", C.L);
    fprintf(fo, "##FILTER=<ID=PASS,Description=\"All filters passed\">\n##FILTER=<ID=RefCall,Description=\"No variant\">\n");
    fprintf(fo, "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Reads used in the local re-alignment\">\n");
    fprintf(fo, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n");
    fprintf(fo, "##INFO=<ID=NREF,Number=1,Type=Integer,Description=\"Reads that do not carry the (first) alternate allele\">\n");
    fprintf(fo, "##INFO=<ID=NALT,Number=1,Type=Integer,Description=\"Reads supporting the (first) alternate allele\">\n");
    fprintf(fo, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n");
    size_t total = 0;
    for (auto& s : outs) { fwrite(s.data(), 1, s.size(), fo); total += s.size(); }
    if (total == 0) fprintf(fo, "chr20\t1\t.\t%c\t.\t0\tRefCall\t.\tGT\t0/0\n", C.refRaw[0]);
    fclose(fo);
    if (C.dbg) fclose(C.dbg);
    return 0;
}
