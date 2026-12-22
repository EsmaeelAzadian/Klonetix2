// INS-025: facts about a FASTQ file needed to decide whether two files are the two reads of
// one sample: the number of reads and the first read ID. Plain or gzipped (zlib reads both).
#include <Rcpp.h>
#include <zlib.h>
#include <string>
#include <vector>
#include <cmath>
using namespace Rcpp;

// [[Rcpp::export]]
List fastq_file_facts_cpp(std::string path) {
  gzFile fh = gzopen(path.c_str(), "rb");
  if (fh == NULL) return List::create(Named("reads") = NA_REAL, Named("first_id") = NA_STRING,
                                      Named("complete") = false);
  gzbuffer(fh, 1 << 20);
  const int BUFSZ = 1 << 20;
  std::vector<char> buf(BUFSZ);
  double lines = 0; bool last_nl = true; std::string first;
  bool have_first = false; bool in_first = true;
  int n;
  while ((n = gzread(fh, buf.data(), BUFSZ)) > 0) {
    for (int i = 0; i < n; i++) {
      char c = buf[i];
      if (in_first) { if (c == '\n' || c == '\r') { in_first = false; have_first = true; } else first.push_back(c); }
      if (c == '\n') lines++;
    }
    last_nl = buf[n - 1] == '\n';
  }
  int err = 0; gzerror(fh, &err);
  bool ok = (n == 0) && (err == Z_OK || err == Z_STREAM_END);
  gzclose(fh);
  if (!last_nl) lines++;
  if (!have_first && !first.empty()) have_first = true;
  // read ID: the header up to the first space, without a trailing /1 or /2
  std::string id = first;
  size_t sp = id.find_first_of(" \t");
  if (sp != std::string::npos) id = id.substr(0, sp);
  if (id.size() > 2 && id[id.size() - 2] == '/' && (id.back() == '1' || id.back() == '2')) id = id.substr(0, id.size() - 2);
  return List::create(Named("reads") = std::floor(lines / 4.0),
                      Named("first_id") = have_first && !id.empty() && id[0] == '@' ? String(id) : String(NA_STRING),
                      Named("complete") = ok && (std::fmod(lines, 4.0) == 0));
}
