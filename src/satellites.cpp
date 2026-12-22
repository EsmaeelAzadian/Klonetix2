#include <Rcpp.h>
using namespace Rcpp;

// For each child sequence, the nearest parent (Hamming distance <= max_d;
// every sequence must have the same length, INS-029)
// among the first n_scan[i] parents (parents sorted by abundance, largest
// first). Ties go to the larger parent. Returns 1-based indices (NA if none)
// and the distances.
// [[Rcpp::export]]
List nearest_parent_cpp(CharacterVector children, CharacterVector parents,
                        IntegerVector n_scan, int max_d) {
  int nc = children.size(), np = parents.size();
  std::vector<std::string> P(np);
  for (int j = 0; j < np; j++) P[j] = as<std::string>(parents[j]);
  IntegerVector best(nc, NA_INTEGER), dist(nc, NA_INTEGER);
  for (int i = 0; i < nc; i++) {
    if (i % 256 == 0) Rcpp::checkUserInterrupt();
    std::string c = as<std::string>(children[i]);
    size_t L = c.size();
    int lim = std::min(n_scan[i], np), bd = max_d + 1, bj = -1;
    for (int j = 0; j < lim; j++) {
      const std::string &p = P[j];
      if (p.size() != L) Rcpp::stop("nearest_parent_cpp: sequences of different lengths (%d and %d)", (int) L, (int) p.size());
      if (p == c) continue;
      int d = 0;
      for (size_t k = 0; k < L && d < bd; k++) if (p[k] != c[k]) d++;
      if (d < bd) { bd = d; bj = j; if (d == 1) break; }
    }
    if (bj >= 0) { best[i] = bj + 1; dist[i] = bd; }
  }
  return List::create(_["parent"] = best, _["distance"] = dist);
}
