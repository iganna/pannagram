#include <Rcpp.h>
#include <vector>
#include <cstring>
using namespace Rcpp;

// Pieces of the correspondence query -> base from HSPs, one pass over the aligned
// strings (the interval version of getCorresp2BaseSign, see getCorresp2BaseIvl).
//
// For every row (HSP): columns with a letter in the base (seq_b) give a base
// position b = beg_b + k * step.b (step.b = -1 when beg_b > end_b) and a value
//   v = q * s.dir,   q - the query position, or 0 if the query has a gap there,
//   s.dir = +1 for dir == 0 and -1 for dir == 1.
// A piece continues while the base moves by step.b and the value moves by step.b
// as well (both non-zero), or both values are zero (an eraser).
// Every piece is reported from its smallest base position.
// Returns list(pan.beg, len, v.beg, ord); ord is the 1-based row number.
// [[Rcpp::export]]
List hspPiecesCpp(CharacterVector seq_q, CharacterVector seq_b,
                  NumericVector beg_q, NumericVector beg_b, NumericVector end_b,
                  NumericVector dir){
  R_xlen_t n = seq_q.size();
  if(seq_b.size() != n || beg_q.size() != n || beg_b.size() != n ||
     end_b.size() != n || dir.size() != n){
    stop("hspPiecesCpp: all arguments must have the same length");
  }
  std::vector<double> out_beg, out_len, out_v, out_ord;

  for(R_xlen_t irow = 0; irow < n; irow++){
    const char* sq = CHAR(STRING_ELT(seq_q, irow));
    const char* sb = CHAR(STRING_ELT(seq_b, irow));
    size_t len_aln = std::strlen(sq);
    if(std::strlen(sb) != len_aln) stop("Aligned strings have different lengths");

    double step_b = (end_b[irow] >= beg_b[irow]) ? 1 : -1;
    double s_dir = (dir[irow] < 0.5) ? 1 : -1;

    double cnt_q = 0, cnt_b = 0;
    bool open = false;
    double b_first = 0, v_first = 0, b_prev = 0, v_prev = 0, len = 0;

    auto flush = [&](){
      if(!open) return;
      double b_last = b_prev, v_last = v_prev;
      if(step_b > 0){
        out_beg.push_back(b_first); out_v.push_back(v_first);
      } else {
        out_beg.push_back(b_last);  out_v.push_back(v_last);
      }
      out_len.push_back(len);
      out_ord.push_back(irow + 1);
      open = false;
    };

    for(size_t k = 0; k < len_aln; k++){
      bool has_q = sq[k] != '-';
      bool has_b = sb[k] != '-';
      if(has_q) cnt_q++;
      if(!has_b) continue;
      cnt_b++;

      double b = beg_b[irow] + (cnt_b - 1) * step_b;
      double v = has_q ? (beg_q[irow] + cnt_q - 1) * s_dir : 0;

      bool cont = open && (b - b_prev == step_b) &&
        (((v != 0) && (v_prev != 0) && (v - v_prev == step_b)) ||
         ((v == 0) && (v_prev == 0)));
      if(cont){
        len++;
      } else {
        flush();
        open = true;
        b_first = b; v_first = v; len = 1;
      }
      b_prev = b; v_prev = v;
    }
    flush();
  }

  return List::create(_["pan.beg"] = wrap(out_beg),
                      _["len"]     = wrap(out_len),
                      _["v.beg"]   = wrap(out_v),
                      _["ord"]     = wrap(out_ord));
}
