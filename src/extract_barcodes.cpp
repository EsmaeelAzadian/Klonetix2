// Klonetix: generic barcode extraction (C++ backend), driven by a barcode spec
//
// Reads plain or gzipped FASTQ (zlib reads both transparently), finds the
// constant anchor flanking the barcode in R1 and/or R2, builds a quality-aware
// consensus, checks the GFP / BFP / mCherry structural pattern and tallies
// distinct barcode fragments per file.
//
// Every fragment is reported in R1 (5'->3') orientation together with which
// part of the nominal barcode it covers:
//   "full" = all barcode_length positions
//   "5p"   = a prefix  (positions 1..k), e.g. R1 read ending early
//   "3p"   = a suffix  (positions L-k+1..L), e.g. R2-only read ending early
// This matters downstream: a short R2 fragment is the END of the barcode and
// must be matched against reference suffixes, not prefixes.

#include <Rcpp.h>
#include <zlib.h>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>

using namespace Rcpp;

namespace {

const int BUFSZ = 1 << 16;

struct GzReader {
  gzFile fh;
  char buf[BUFSZ];
  bool ok;
  bool damaged;   // the file ends inside a record, or is not FASTQ past some point
  explicit GzReader(const std::string &path) : fh(nullptr), ok(false), damaged(false) {
    if (path.empty()) return;
    fh = gzopen(path.c_str(), "rb");
    if (fh) { gzbuffer(fh, 1 << 17); ok = true; }
  }
  ~GzReader() { if (fh) gzclose(fh); }
  bool getline(std::string &out) {
    out.clear();
    if (!ok) return false;
    while (true) {
      char *r = gzgets(fh, buf, BUFSZ);
      if (r == nullptr) return !out.empty();
      out.append(buf);
      if (!out.empty() && out.back() == '\n') {
        out.pop_back();
        if (!out.empty() && out.back() == '\r') out.pop_back();
        return true;
      }
    }
  }
  // read one 4-line FASTQ record; returns false at EOF
  // A truncated or corrupt file is reported (damaged = true), not read as garbage:
  // a header that does not start with '@', a record cut short, a quality line of the
  // wrong length, or a gzip stream that ends early.
  bool record(std::string &seq, std::string &qual) {
    std::string h, p;
    do {   // blank lines between records (e.g. a trailing newline) are not damage
      if (!getline(h)) { check_stream(); return false; }
    } while (h.empty());
    if (h[0] != '@') { damaged = true; return false; }
    if (!getline(seq) || !getline(p) || !getline(qual) || p.empty() || p[0] != '+' ||
        qual.size() != seq.size()) { damaged = true; return false; }
    return true;
  }
  void check_stream() {
    if (!fh) return;
    int e = Z_OK;
    gzerror(fh, &e);
    if (e != Z_OK && e != Z_STREAM_END) damaged = true;
  }
};

inline char comp(char c) {
  switch (c) {
  case 'A': return 'T'; case 'T': return 'A';
  case 'G': return 'C'; case 'C': return 'G';
  default:  return 'N';
  }
}

std::string revcomp(const std::string &s) {
  std::string r(s.size(), 'N');
  for (size_t i = 0; i < s.size(); i++) r[s.size() - 1 - i] = comp(s[i]);
  return r;
}

// IUPAC code -> bitmask of allowed bases (A=1, C=2, G=4, T=8)
int iupac_mask(char c) {
  switch (c) {
  case 'A': return 1; case 'C': return 2; case 'G': return 4; case 'T': return 8;
  case 'R': return 1|4; case 'Y': return 2|8; case 'S': return 2|4; case 'W': return 1|8;
  case 'K': return 4|8; case 'M': return 1|2; case 'B': return 2|4|8; case 'D': return 1|4|8;
  case 'H': return 1|2|8; case 'V': return 1|2|4;
  default:  return 15;  // N
  }
}
inline int base_bit(char b) {
  switch (b) { case 'A': return 1; case 'C': return 2; case 'G': return 4; case 'T': return 8; default: return 0; }
}

struct Library {
  std::string name;
  std::vector<int> mask;
};

// number of positions where fragment `bc` (starting at barcode position
// `offset`) breaks the library pattern; -1 if it runs past the pattern
int pattern_mismatches(const std::string &bc, int offset, const Library &lib) {
  int mm = 0;
  for (size_t i = 0; i < bc.size(); i++) {
    size_t p = offset + i;
    if (p >= lib.mask.size()) return -1;
    if (!(lib.mask[p] & base_bit(bc[i]))) mm++;
  }
  return mm;
}


// first position of `anchor` in `s` with at most `mm` mismatches
size_t find_anchor(const std::string &s, const std::string &anchor, int mm) {
  size_t pos = s.find(anchor);
  if (pos != std::string::npos || mm <= 0) return pos;
  const size_t a = anchor.size();
  if (s.size() < a) return std::string::npos;
  for (size_t i = 0; i + a <= s.size(); i++) {
    int d = 0;
    for (size_t j = 0; j < a && d <= mm; j++) if (s[i + j] != anchor[j]) d++;
    if (d <= mm) return i;
  }
  return std::string::npos;
}

// where the barcode starts in a read; -1 if not found
long barcode_start(const std::string &s, const std::string &anchor, int mm, int start) {
  if (anchor.empty()) return start;
  size_t pos = find_anchor(s, anchor, mm);
  if (pos == std::string::npos) return -1;
  return (long)(pos + anchor.size() + start);
}

// the sequence expected right after the barcode; checked only where the
// read is long enough to contain it
bool after_ok(const std::string &s, long pos, const std::string &after, int mm) {
  if (after.empty()) return true;
  long avail = (long)s.size() - pos;
  if (avail <= 0) return true;
  int n = (int)std::min<long>(avail, (long)after.size());
  int d = 0;
  for (int j = 0; j < n; j++) if (s[pos + j] != after[j]) d++;
  return d <= mm;
}

} // namespace

// [[Rcpp::export]]
List extract_barcodes_cpp(CharacterVector r1_files,
                          CharacterVector r2_files,
                          std::string reads_mode,
                          int barcode_length,
                          int min_length,
                          std::string anchor_r1, int mm_r1, int start_r1, bool rev_r1,
                          std::string after_r1,
                          std::string anchor_r2, int mm_r2, int start_r2, bool rev_r2,
                          std::string after_r2,
                          CharacterVector lib_names,
                          CharacterVector lib_patterns,
                          int cb_read = 0, int cb_start = 0, int cb_len = 0,
                          int umi_read = 0, int umi_start = 0, int umi_len = 0,
                          int pattern_mm = 0) {
  const int L = barcode_length;
  std::vector<Library> libs;
  for (int i = 0; i < lib_names.size(); i++) {
    Library lb; lb.name = as<std::string>(lib_names[i]);
    std::string pat = as<std::string>(lib_patterns[i]);
    for (char c : pat) lb.mask.push_back(iupac_mask(c));
    libs.push_back(lb);
  }
  const bool use_r1 = (reads_mode == "BOTH" || reads_mode == "R1_ONLY");
  const bool use_r2 = (reads_mode == "BOTH" || reads_mode == "R2_ONLY");
  // single-cell mode: cell barcode and UMI taken from fixed positions
  const bool sc = cb_read > 0;
  const bool need_r1 = reads_mode != "R2_ONLY" || cb_read == 1 || umi_read == 1;

  std::vector<int> o_file, o_count, o_len;
  std::vector<std::string> o_seq, o_end, o_fp, o_cb, o_umi;

  const int nf = r1_files.size();
  IntegerVector s_reads(nf), s_anchor1(nf), s_anchor2(nf), s_short(nf),
      s_withN(nf), s_badpattern(nf), s_patfix(nf), s_kept(nf), s_full(nf), s_after(nf), s_nocb(nf), s_cbN(nf);
  NumericVector s_r1len(nf), s_r2len(nf);
  LogicalVector s_desync(nf), s_dam1(nf), s_dam2(nf);

  for (int f = 0; f < nf; f++) {
    Rcpp::checkUserInterrupt();
    std::string p1 = as<std::string>(r1_files[f]);
    std::string p2 = as<std::string>(r2_files[f]);
    if (p2 == "NA") p2 = "";
    GzReader in1(need_r1 ? p1 : "");
    GzReader in2(use_r2 ? p2 : "");
    if (need_r1 && !in1.ok) stop("Cannot open R1 file: " + p1);
    if (use_r2 && !p2.empty() && !in2.ok) stop("Cannot open R2 file: " + p2);
    if (reads_mode == "R2_ONLY" && !in2.ok) stop("R2_ONLY mode but no readable R2 file for: " + p1);

    std::unordered_map<std::string, int> tally;
    std::string s1, q1, s2, q2;
    long n = 0; double sum1 = 0, sum2 = 0;

    while (true) {
      bool got1 = false, got2 = false;
      if (in1.ok) got1 = in1.record(s1, q1);
      if (in2.ok) got2 = in2.record(s2, q2);
      if (reads_mode == "R2_ONLY") {
        if (!got2) { if (got1) s_desync[f] = true; break; }
        if (need_r1 && !got1) { s_desync[f] = true; break; }
      } else {
        if (!got1) { if (got2) s_desync[f] = true; break; }
        if (in2.ok && !got2) { s_desync[f] = true; }
      }
      n++;
      if (got1) sum1 += s1.size();
      if (got2) sum2 += s2.size();

      // cell barcode and UMI (single-cell mode)
      std::string cbs, umis;
      if (sc) {
        const std::string &rc = cb_read == 1 ? s1 : s2;
        bool okc = (cb_read == 1 ? got1 : got2) && (int)rc.size() >= cb_start + cb_len;
        if (okc) cbs = rc.substr(cb_start, cb_len);
        if (okc && umi_read > 0) {
          const std::string &ru = umi_read == 1 ? s1 : s2;
          okc = (umi_read == 1 ? got1 : got2) && (int)ru.size() >= umi_start + umi_len;
          if (okc) umis = ru.substr(umi_start, umi_len);
        }
        // one N is tolerated (a failed sequencing cycle puts an N at the same
        // position in every read); cell barcodes with an N are corrected
        // against the whitelist later
        if (!okc || std::count(cbs.begin(), cbs.end(), 'N') > 1 || std::count(umis.begin(), umis.end(), 'N') > 1) {
          s_nocb[f]++; continue;
        }
        if (cbs.find('N') != std::string::npos || umis.find('N') != std::string::npos) s_cbN[f]++;
      }

      // slice each read; a forward read covers barcode positions [0, k),
      // a reverse read (reverse-complemented) covers [L-k, L)
      int k1 = 0; std::string b1, bq1;
      if (use_r1 && got1) {
        long st = barcode_start(s1, anchor_r1, mm_r1, start_r1);
        if (st >= 0 && !after_ok(s1, st + L, after_r1, mm_r1)) { s_after[f]++; st = -1; }
        if (st >= 0) {
          s_anchor1[f]++;
          k1 = std::min<int>(L, (int)s1.size() - (int)st);
          if (k1 > 0) {
            b1 = s1.substr(st, k1); bq1 = q1.substr(st, k1);
            if (rev_r1) { b1 = revcomp(b1); bq1 = std::string(bq1.rbegin(), bq1.rend()); }
          } else k1 = 0;
        }
      }
      int k2 = 0; std::string b2, bq2;
      if (use_r2 && got2) {
        long st = barcode_start(s2, anchor_r2, mm_r2, start_r2);
        if (st >= 0 && !after_ok(s2, st + L, after_r2, mm_r2)) { s_after[f]++; st = -1; }
        if (st >= 0) {
          s_anchor2[f]++;
          k2 = std::min<int>(L, (int)s2.size() - (int)st);
          if (k2 > 0) {
            b2 = s2.substr(st, k2); bq2 = q2.substr(st, k2);
            if (rev_r2) { b2 = revcomp(b2); bq2 = std::string(bq2.rbegin(), bq2.rend()); }
          } else k2 = 0;
        }
      }

      // quality-aware consensus over the nominal barcode positions
      std::string cons(L, '.');
      std::vector<int> cq(L, -1);
      auto place = [&](const std::string &b, const std::string &bq, int k, bool rev) {
        for (int j = 0; j < k; j++) {
          int p = rev ? L - k + j : j;
          char c = b[j]; int q = bq[j] - 33;
          if (cq[p] < 0 || cons[p] == 'N') { cons[p] = c; cq[p] = q; }
          else if (c == 'N') { /* keep first read */ }
          else if (cons[p] != c && q > cq[p]) { cons[p] = c; cq[p] = q; }
        }
      };
      place(b1, bq1, k1, rev_r1);
      place(b2, bq2, k2, rev_r2);
      int kp = std::max(rev_r1 ? 0 : k1, rev_r2 ? 0 : k2);   // covered from the start
      int ks = std::max(rev_r1 ? k1 : 0, rev_r2 ? k2 : 0);   // covered from the end
      // determine covered contiguous fragment
      std::string frag, end; int offset = 0;
      bool full = true;
      for (int i = 0; i < L; i++) if (cq[i] < 0) { full = false; break; }
      if (full) { frag = cons; end = "full"; offset = 0; }
      else if (kp >= ks && kp > 0) { frag = cons.substr(0, kp); end = "5p"; offset = 0; }
      else if (ks > 0) { frag = cons.substr(L - ks); end = "3p"; offset = L - ks; }

      if (frag.empty() || (int)frag.size() < min_length) { s_short[f]++; continue; }
      if (frag.find('N') != std::string::npos) { s_withN[f]++; continue; }
      // library = the pattern the fragment fits best; up to `pattern_mm`
      // positions may break it (real barcodes and library entries do), but
      // the best library must be unique
      std::string fp; int best = 1 << 30, nbest = 0;
      for (const Library &lb : libs) {
        int mm = pattern_mismatches(frag, offset, lb);
        if (mm < 0) continue;
        if (mm < best) { best = mm; fp = lb.name; nbest = 1; } else if (mm == best) nbest++;
      }
      if (fp.empty() || best > pattern_mm || nbest > 1) { s_badpattern[f]++; continue; }
      if (best > 0) s_patfix[f]++;
      s_kept[f]++;
      if (end == "full") s_full[f]++;
      if (sc) tally[frag + "\t" + end + "\t" + fp + "\t" + cbs + "\t" + umis]++;
      else tally[frag + "\t" + end + "\t" + fp]++;
    }
    s_reads[f] = n;
    s_dam1[f] = in1.damaged;
    s_dam2[f] = in2.damaged;
    s_r1len[f] = n ? sum1 / n : NA_REAL;
    s_r2len[f] = n ? sum2 / n : NA_REAL;

    // emit, sorted by count (desc) for readability
    std::vector<std::pair<std::string, int>> v(tally.begin(), tally.end());
    std::sort(v.begin(), v.end(), [](const std::pair<std::string,int> &a,
                                     const std::pair<std::string,int> &b) {
      return a.second != b.second ? a.second > b.second : a.first < b.first; });
    for (auto &kv : v) {
      size_t t1 = kv.first.find('\t'), t2 = kv.first.find('\t', t1 + 1);
      std::string sq = kv.first.substr(0, t1);
      o_file.push_back(f);
      o_seq.push_back(sq);
      o_end.push_back(kv.first.substr(t1 + 1, t2 - t1 - 1));
      if (sc) {
        size_t t3 = kv.first.find('\t', t2 + 1), t4 = kv.first.find('\t', t3 + 1);
        o_fp.push_back(kv.first.substr(t2 + 1, t3 - t2 - 1));
        o_cb.push_back(kv.first.substr(t3 + 1, t4 - t3 - 1));
        o_umi.push_back(kv.first.substr(t4 + 1));
      } else {
        o_fp.push_back(kv.first.substr(t2 + 1));
      }
      o_len.push_back((int)sq.size());
      o_count.push_back(kv.second);
    }
  }

  DataFrame counts = sc ?
    DataFrame::create(
      Named("file_index") = o_file, Named("count") = o_count,
      Named("barcode_sequence") = o_seq, Named("end") = o_end,
      Named("length") = o_len, Named("FP") = o_fp,
      Named("cell_barcode") = o_cb, Named("umi") = o_umi,
      Named("stringsAsFactors") = false) :
    DataFrame::create(
      Named("file_index") = o_file, Named("count") = o_count,
      Named("barcode_sequence") = o_seq, Named("end") = o_end,
      Named("length") = o_len, Named("FP") = o_fp,
      Named("stringsAsFactors") = false);
  DataFrame stats = DataFrame::create(
    Named("file_index") = seq_len(nf) - 1,
    Named("reads") = s_reads, Named("mean_len_R1") = s_r1len,
    Named("mean_len_R2") = s_r2len, Named("anchor_R1") = s_anchor1,
    Named("anchor_R2") = s_anchor2, Named("too_short") = s_short,
    Named("failed_after") = s_after, Named("contains_N") = s_withN, Named("failed_pattern") = s_badpattern, Named("kept_pattern_mismatch") = s_patfix,
    Named("kept") = s_kept, Named("kept_full_length") = s_full,
    Named("R1_R2_out_of_sync") = s_desync,
    Named("damaged_R1") = s_dam1, Named("damaged_R2") = s_dam2,
    Named("no_cell_barcode") = s_nocb, Named("cb_umi_with_N") = s_cbN);
  return List::create(Named("counts") = counts, Named("stats") = stats);
}
