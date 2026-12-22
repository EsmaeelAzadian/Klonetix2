// Rarefaction: draw `depth` reads without replacement from a count vector
// (multivariate hypergeometric, by sequential conditional draws).
#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
IntegerVector rarefy_cpp(IntegerVector x, int depth) {
  const int n = x.size();
  double total = 0;
  for (int i = 0; i < n; i++) total += x[i];
  IntegerVector out(n);
  if (depth >= total) { for (int i = 0; i < n; i++) out[i] = x[i]; return out; }
  double remaining = total; int need = depth;
  for (int i = 0; i < n && need > 0; i++) {
    if (x[i] <= 0) continue;
    double others = remaining - x[i];
    int k = (int) R::rhyper((double) x[i], others, (double) need);
    out[i] = k; need -= k; remaining = others;
  }
  return out;
}
