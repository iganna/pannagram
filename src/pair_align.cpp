#include <Rcpp.h>
#include <vector>
#include <string>
#include <algorithm>
using namespace Rcpp;

// Global pairwise alignment with affine gaps (Gotoh), in place of a two-sequence MAFFT
// call. Gap of length k costs gap_open + k * gap_ext; a terminal gap (at the start or
// the end of either sequence) costs end_open + k * gap_ext. With a cheap end_open a
// short sequence goes where it matches instead of being pushed to an edge, as in MAFFT.
// A pair with a non-ACGT letter (N, etc.) scores 0.
//
// Returns a 2-row integer matrix: row 1 - position in a (or 0), row 2 - position in b
// (or 0), positions 1-based, in the order of the alignment columns.
// Memory: one byte of traceback per cell, (len.a + 1) * (len.b + 1) bytes.

static inline int nt_code(char c){
  switch(c){
  case 'A': case 'a': return 0;
  case 'C': case 'c': return 1;
  case 'G': case 'g': return 2;
  case 'T': case 't': return 3;
  default: return 4;
  }
}

// [[Rcpp::export]]
IntegerMatrix alignPairCpp(std::string a, std::string b,
                           int match = 10, int mismatch = -10,
                           int gap_open = 30, int gap_ext = 1, int end_open = 0){
  const int n = a.size(), m = b.size();
  const long NEG = -1000000000L;

  std::vector<int> ca(n), cb(m);
  for(int i = 0; i < n; i++) ca[i] = nt_code(a[i]);
  for(int j = 0; j < m; j++) cb[j] = nt_code(b[j]);

  // trace bits: 0-1 best state of H (0 = M, 1 = X, 2 = Y),
  //             2 - X extends X (else opens from H), 3 - Y extends Y (else opens from H)
  // X - a letter of a against a gap (moves i), Y - a letter of b against a gap (moves j)
  std::vector<unsigned char> tr((size_t)(n + 1) * (m + 1), 0);
  auto T = [&](int i, int j) -> unsigned char& { return tr[(size_t)i * (m + 1) + j]; };

  std::vector<long> H_prev(m + 1), H_cur(m + 1), X_prev(m + 1), X_cur(m + 1);
  long Y;

  H_prev[0] = 0; X_prev[0] = NEG;
  for(int j = 1; j <= m; j++){
    H_prev[j] = -(end_open + (long)j * gap_ext);
    X_prev[j] = NEG;
    T(0, j) = 2 | (j > 1 ? 8 : 0);
  }

  for(int i = 1; i <= n; i++){
    H_cur[0] = -(end_open + (long)i * gap_ext);
    X_cur[0] = H_cur[0];
    T(i, 0) = 1 | (i > 1 ? 4 : 0);
    Y = NEG;
    const int ai = ca[i - 1];
    const int open_y = (i == n) ? end_open : gap_open;   // gap in a after its last letter
    for(int j = 1; j <= m; j++){
      unsigned char t = 0;
      const int bj = cb[j - 1];
      long s = (ai == 4 || bj == 4) ? 0 : (ai == bj ? match : mismatch);
      long M = H_prev[j - 1] + s;

      const int open_x = (j == m) ? end_open : gap_open; // gap in b after its last letter
      long x_open = H_prev[j] - open_x - gap_ext, x_ext = X_prev[j] - gap_ext;
      long X;
      if(x_ext > x_open){ X = x_ext; t |= 4; } else X = x_open;

      long y_open = H_cur[j - 1] - open_y - gap_ext, y_ext = Y - gap_ext;
      if(y_ext > y_open){ Y = y_ext; t |= 8; } else Y = y_open;

      long H = M;                                  // ties: M, then X, then Y
      if(X > H){ H = X; t = (t & ~3) | 1; }
      if(Y > H){ H = Y; t = (t & ~3) | 2; }
      H_cur[j] = H; X_cur[j] = X;
      T(i, j) = t;
    }
    std::swap(H_prev, H_cur); std::swap(X_prev, X_cur);
  }

  // ---- Traceback ----
  std::vector<int> p1, p2;
  p1.reserve(n + m); p2.reserve(n + m);
  int i = n, j = m;
  int state = T(n, m) & 3;
  while(i > 0 || j > 0){
    if(i == 0) state = 2;
    if(j == 0) state = 1;
    unsigned char t = T(i, j);
    if(state == 0){
      p1.push_back(i); p2.push_back(j);
      i--; j--;
      state = T(i, j) & 3;
    } else if(state == 1){
      p1.push_back(i); p2.push_back(0);
      bool ext = t & 4;
      i--;
      state = ext ? 1 : (T(i, j) & 3);
    } else {
      p1.push_back(0); p2.push_back(j);
      bool ext = t & 8;
      j--;
      state = ext ? 2 : (T(i, j) & 3);
    }
  }

  const int ncol = p1.size();
  IntegerMatrix res(2, ncol);
  for(int k = 0; k < ncol; k++){
    res(0, k) = p1[ncol - 1 - k];
    res(1, k) = p2[ncol - 1 - k];
  }
  return res;
}
