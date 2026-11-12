// HapSieve I/O layer: DEFLATE decoder, BGZF reader, BAM header / BAI index, FASTA.
// Everything here is written from the format specifications (RFC 1951, SAM/BAM spec).
#pragma once
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
#include <unistd.h>
#include <fcntl.h>
#include <sys/stat.h>

typedef uint8_t u8;
typedef uint16_t u16;
typedef uint32_t u32;
typedef uint64_t u64;

static inline u32 ld32(const u8* p) { u32 v; memcpy(&v, p, 4); return v; }
static inline u16 ld16(const u8* p) { u16 v; memcpy(&v, p, 2); return v; }
static inline u64 ld64(const u8* p) { u64 v; memcpy(&v, p, 8); return v; }

// ---------------------------------------------------------------- inflate
struct HuffTab {
    static const int FB = 10;
    u16 count[16];
    u16 symbol[288];
    u16 fast[1 << FB];
    void build(const u8* lens, int n) {
        memset(count, 0, sizeof count);
        for (int i = 0; i < n; i++) count[lens[i]]++;
        count[0] = 0;
        u16 offs[17];
        offs[1] = 0;
        for (int l = 1; l < 16; l++) offs[l + 1] = offs[l] + count[l];
        for (int i = 0; i < n; i++)
            if (lens[i]) symbol[offs[lens[i]]++] = (u16)i;
        memset(fast, 0, sizeof fast);
        u32 code = 0, next[16];
        for (int l = 1; l <= 15; l++) { next[l] = code; code = (code + count[l]) << 1; }
        for (int i = 0; i < n; i++) {
            int l = lens[i];
            if (!l) continue;
            u32 c = next[l]++;
            if (l <= FB) {
                u32 rev = 0;
                for (int b = 0; b < l; b++) if (c & (1u << b)) rev |= 1u << (l - 1 - b);
                for (u32 k = rev; k < (1u << FB); k += (1u << l)) fast[k] = (u16)((i << 4) | l);
            }
        }
    }
};

struct Inflater {
    HuffTab fixLit, fixDist, lit, dist, clen;
    Inflater() {
        u8 l[288];
        for (int i = 0; i < 144; i++) l[i] = 8;
        for (int i = 144; i < 256; i++) l[i] = 9;
        for (int i = 256; i < 280; i++) l[i] = 7;
        for (int i = 280; i < 288; i++) l[i] = 8;
        fixLit.build(l, 288);
        for (int i = 0; i < 30; i++) l[i] = 5;
        fixDist.build(l, 30);
    }
    static inline int dec(const HuffTab& h, u64& buf, int& cnt) {
        u16 e = h.fast[buf & ((1 << HuffTab::FB) - 1)];
        if (e) { int l = e & 15; buf >>= l; cnt -= l; return e >> 4; }
        int code = 0, first = 0, index = 0;
        for (int len = 1; len <= 15; len++) {
            code |= (int)(buf & 1); buf >>= 1; cnt--;
            int c = h.count[len];
            if (code - c < first) return h.symbol[index + (code - first)];
            index += c; first += c; first <<= 1; code <<= 1;
        }
        return -1;
    }
    // returns number of bytes written, or -1 on error
    long inflate(const u8* in, size_t inLen, u8* out, size_t cap) {
        static const u16 lbase[29] = {3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258};
        static const u16 lext[29] = {0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0};
        static const u16 dbase[30] = {1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577};
        static const u16 dext[30] = {0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13};
        static const u8 order[19] = {16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15};
        u64 buf = 0; int cnt = 0;
        const u8* p = in; const u8* end = in + inLen;
        size_t op = 0;
#define REFILL() do { \
        if (p + 8 <= end) { buf |= ld64(p) << cnt; p += (63 - cnt) >> 3; cnt |= 56; } \
        else { while (cnt <= 56 && p < end) { buf |= (u64)(*p++) << cnt; cnt += 8; } } } while (0)
        int last;
        do {
            REFILL();
            last = (int)(buf & 1); int type = (int)((buf >> 1) & 3); buf >>= 3; cnt -= 3;
            if (type == 0) {
                int drop = cnt & 7; buf >>= drop; cnt -= drop;
                p -= cnt / 8; buf = 0; cnt = 0;
                if (p + 4 > end) return -1;
                size_t len = ld16(p); p += 4;
                if (p + len > end || op + len > cap) return -1;
                memcpy(out + op, p, len); p += len; op += len;
                continue;
            }
            const HuffTab* L; const HuffTab* D;
            if (type == 1) { L = &fixLit; D = &fixDist; }
            else if (type == 2) {
                int hlit = (int)(buf & 31) + 257, hdist = (int)((buf >> 5) & 31) + 1, hclen = (int)((buf >> 10) & 15) + 4;
                buf >>= 14; cnt -= 14;
                u8 cl[19]; memset(cl, 0, 19);
                for (int i = 0; i < hclen; i++) {
                    if (cnt < 3) REFILL();
                    cl[order[i]] = (u8)(buf & 7); buf >>= 3; cnt -= 3;
                }
                clen.build(cl, 19);
                u8 lens[320]; int idx = 0;
                while (idx < hlit + hdist) {
                    REFILL();
                    int s = dec(clen, buf, cnt);
                    if (s < 0) return -1;
                    if (s < 16) lens[idx++] = (u8)s;
                    else {
                        int rep; u8 v = 0;
                        if (s == 16) { if (!idx) return -1; v = lens[idx - 1]; rep = 3 + (int)(buf & 3); buf >>= 2; cnt -= 2; }
                        else if (s == 17) { rep = 3 + (int)(buf & 7); buf >>= 3; cnt -= 3; }
                        else { rep = 11 + (int)(buf & 127); buf >>= 7; cnt -= 7; }
                        if (idx + rep > hlit + hdist) return -1;
                        while (rep--) lens[idx++] = v;
                    }
                }
                lit.build(lens, hlit); dist.build(lens + hlit, hdist);
                L = &lit; D = &dist;
            } else return -1;
            for (;;) {
                REFILL();
                int s = dec(*L, buf, cnt);
                if (s < 256) {
                    if (s < 0 || op >= cap) return -1;
                    out[op++] = (u8)s;
                    // a second literal fits in the bits already buffered
                    s = dec(*L, buf, cnt);
                    if (s < 256) { if (s < 0 || op >= cap) return -1; out[op++] = (u8)s; continue; }
                }
                if (s == 256) break;
                s -= 257;
                if (s >= 29) return -1;
                int len = lbase[s] + (int)(buf & ((1u << lext[s]) - 1)); buf >>= lext[s]; cnt -= lext[s];
                if (cnt < 32) REFILL();
                int ds = dec(*D, buf, cnt);
                if (ds < 0 || ds >= 30) return -1;
                size_t d = dbase[ds] + (size_t)(buf & ((1u << dext[ds]) - 1)); buf >>= dext[ds]; cnt -= dext[ds];
                if (d > op || op + len > cap) return -1;
                const u8* src = out + op - d; u8* dst = out + op;
                if (d >= (size_t)len) memcpy(dst, src, len);
                else for (int k = 0; k < len; k++) dst[k] = src[k];
                op += len;
            }
        } while (!last);
#undef REFILL
        return (long)op;
    }
};

// ---------------------------------------------------------------- BGZF
struct Bgzf {
    int fd = -1; off_t fsize = 0;
    std::vector<u8> fbuf; off_t fOff = 0; size_t fLen = 0;
    std::vector<u8> ubuf; int ulen = 0, upos = 0; off_t curOff = 0, nextOff = 0;
    Inflater inf;
    bool err = false;
    bool open(const char* path) {
        fd = ::open(path, O_RDONLY);
        if (fd < 0) return false;
        struct stat st; if (fstat(fd, &st) != 0) return false;
        fsize = st.st_size;
        fbuf.resize(1 << 19); ubuf.resize(65536 + 64);
        return true;
    }
    ~Bgzf() { if (fd >= 0) ::close(fd); }
    const u8* need(off_t off, size_t n) {
        if (off + (off_t)n > fsize) return nullptr;
        if (off < fOff || off + (off_t)n > fOff + (off_t)fLen) {
            size_t want = std::max(n, fbuf.size());
            if (off + (off_t)want > fsize) want = (size_t)(fsize - off);
            if (want > fbuf.size()) fbuf.resize(want);
            size_t got = 0;
            while (got < want) {
                ssize_t k = pread(fd, fbuf.data() + got, want - got, off + got);
                if (k <= 0) break;
                got += (size_t)k;
            }
            fOff = off; fLen = got;
            if (got < n) return nullptr;
        }
        return fbuf.data() + (off - fOff);
    }
    bool loadBlock(off_t off) {
        for (;;) {
            const u8* h = need(off, 18);
            if (!h) return false;
            if (h[0] != 31 || h[1] != 139) { err = true; return false; }
            int xlen = h[10] | (h[11] << 8);
            h = need(off, 12 + xlen);
            if (!h) return false;
            int bsize = -1;
            for (int i = 0; i + 4 <= xlen;) {
                int slen = h[12 + i + 2] | (h[12 + i + 3] << 8);
                if (h[12 + i] == 66 && h[12 + i + 1] == 67) bsize = (h[12 + i + 4] | (h[12 + i + 5] << 8)) + 1;
                i += 4 + slen;
            }
            if (bsize < 0) { err = true; return false; }
            const u8* blk = need(off, bsize);
            if (!blk) return false;
            u32 isize = ld32(blk + bsize - 4);
            curOff = off; nextOff = off + bsize;
            if (isize == 0) { off = nextOff; continue; }
            long got = inf.inflate(blk + 12 + xlen, bsize - xlen - 20, ubuf.data(), 65536);
            if (got != (long)isize) { err = true; fprintf(stderr, "hapsieve: inflate error at %lld\n", (long long)off); return false; }
            ulen = (int)got; upos = 0;
            return true;
        }
    }
    bool seek(u64 voff) {
        ulen = upos = 0;
        if (!loadBlock((off_t)(voff >> 16))) return false;
        upos = (int)(voff & 0xffff);
        return true;
    }
    bool read(u8* dst, size_t n) {
        while (n) {
            if (upos >= ulen) { if (!loadBlock(nextOff)) return false; }
            size_t k = std::min(n, (size_t)(ulen - upos));
            memcpy(dst, ubuf.data() + upos, k);
            upos += (int)k; dst += k; n -= k;
        }
        return true;
    }
    u64 tell() const {
        if (upos >= ulen) return (u64)nextOff << 16;
        return ((u64)curOff << 16) | (u64)upos;
    }
};

// ---------------------------------------------------------------- BAM header
struct BamHeader {
    std::string text;
    std::vector<std::string> names;
    std::vector<int> lens;
    u64 firstRec = 0;
};

static bool readBamHeader(Bgzf& bz, BamHeader& h) {
    u8 b[8];
    bz.nextOff = 0; bz.ulen = bz.upos = 0;
    if (!bz.read(b, 8) || memcmp(b, "BAM\1", 4) != 0) return false;
    u32 lt = ld32(b + 4);
    h.text.resize(lt);
    if (lt && !bz.read((u8*)&h.text[0], lt)) return false;
    if (!bz.read(b, 4)) return false;
    u32 nref = ld32(b);
    for (u32 i = 0; i < nref; i++) {
        if (!bz.read(b, 4)) return false;
        u32 ln = ld32(b);
        std::string nm(ln, 0);
        if (!bz.read((u8*)&nm[0], ln)) return false;
        if (!nm.empty() && nm.back() == 0) nm.pop_back();
        if (!bz.read(b, 4)) return false;
        h.names.push_back(nm); h.lens.push_back((int)ld32(b));
    }
    h.firstRec = bz.tell();
    return true;
}

// platform: 0 Illumina, 1 PacBio HiFi, 2 ONT
static int platformFromHeader(const std::string& text) {
    size_t p = 0;
    while (p < text.size()) {
        size_t e = text.find('\n', p);
        if (e == std::string::npos) e = text.size();
        if (e - p >= 3 && text.compare(p, 3, "@RG") == 0) {
            std::string line = text.substr(p, e - p);
            size_t q = line.find("\tPL:");
            if (q != std::string::npos) {
                size_t r = line.find('\t', q + 1);
                std::string pl = line.substr(q + 4, r == std::string::npos ? std::string::npos : r - q - 4);
                for (auto& c : pl) c = (char)toupper((unsigned char)c);
                while (!pl.empty() && (pl.back() == '\r' || pl.back() == ' ')) pl.pop_back();
                if (pl.find("PACBIO") != std::string::npos) return 1;
                if (pl.find("ONT") != std::string::npos || pl.find("NANOPORE") != std::string::npos) return 2;
                return 0;
            }
        }
        p = e + 1;
    }
    return 0;
}

// linear index of one reference from a .bai; returns false if unusable
static bool loadBaiLinear(const std::string& path, int tid, std::vector<u64>& lin) {
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) return false;
    std::vector<u8> d;
    u8 tmp[65536]; size_t k;
    while ((k = fread(tmp, 1, sizeof tmp, f)) > 0) d.insert(d.end(), tmp, tmp + k);
    fclose(f);
    size_t p = 0, n = d.size();
    if (n < 8 || memcmp(d.data(), "BAI\1", 4) != 0) return false;
    u32 nref = ld32(d.data() + 4); p = 8;
    for (u32 r = 0; r < nref; r++) {
        if (p + 4 > n) return false;
        u32 nbin = ld32(d.data() + p); p += 4;
        for (u32 b = 0; b < nbin; b++) {
            if (p + 8 > n) return false;
            u32 nch = ld32(d.data() + p + 4); p += 8;
            p += (size_t)nch * 16;
        }
        if (p + 4 > n) return false;
        u32 nint = ld32(d.data() + p); p += 4;
        if (p + (size_t)nint * 8 > n) return false;
        if ((int)r == tid) {
            lin.resize(nint);
            for (u32 i = 0; i < nint; i++) lin[i] = ld64(d.data() + p + (size_t)i * 8);
            return nint > 0;
        }
        p += (size_t)nint * 8;
    }
    return false;
}

// ---------------------------------------------------------------- FASTA
// loads contig `want` (or the first record if absent); raw = upper-case letters, code = 0..3 / 4
static bool loadFasta(const char* path, const std::string& want, std::string& name, std::string& raw) {
    FILE* f = fopen(path, "rb");
    if (!f) return false;
    std::vector<char> buf(1 << 22);
    std::string curName; bool inRec = false, got = false, atLineStart = true, inHeader = false;
    std::string firstName, firstSeq; bool firstDone = false, inFirst = false;
    size_t k;
    std::string hdr;
    while ((k = fread(buf.data(), 1, buf.size(), f)) > 0) {
        for (size_t i = 0; i < k; i++) {
            char c = buf[i];
            if (inHeader) {
                if (c == '\n') {
                    inHeader = false; atLineStart = true;
                    size_t sp = hdr.find_first_of(" \t\r");
                    curName = hdr.substr(0, sp);
                    if (got && inRec) { fclose(f); return true; }
                    inRec = (curName == want);
                    if (inRec) { got = true; name = curName; raw.clear(); }
                    if (inFirst) { inFirst = false; firstDone = true; }
                    if (!firstDone && firstName.empty()) { firstName = curName; inFirst = true; }
                } else hdr.push_back(c);
                continue;
            }
            if (c == '\n') { atLineStart = true; continue; }
            if (atLineStart && c == '>') { inHeader = true; hdr.clear(); continue; }
            atLineStart = false;
            if (c == '\r') continue;
            if (inRec) raw.push_back((char)toupper((unsigned char)c));
            else if (inFirst && !got) firstSeq.push_back((char)toupper((unsigned char)c));
        }
    }
    fclose(f);
    if (got) return true;
    if (!firstName.empty()) { name = firstName; raw.swap(firstSeq); return true; }
    return false;
}
