// GST v3.140. Companion to grid140.py. This program receives dense arrays
// of native 32-bit unsigned words on stdin. It computes D0 by modular row
// elimination at every grid point. The expected BF values are input only
// for the final comparisons. No files are opened.
#include <cstdint>
#include <cstdio>
#include <vector>
#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif
#include <algorithm>
#include <cstring>
using U = uint32_t;
using W = uint64_t;
constexpr U p = 998244353;
constexpr int D = 23, N = 55, NUM = 26 * 55;
static inline U mul(U a, U b) { return (W)a * b % p; }
static inline U powmod(U a, U n) {
  U b = 1;
  while (n) {
    if (n & 1)
      b = mul(a, b);
    a = mul(a, a);
    n >>= 1;
  }
  return b;
}
static inline U det(U A[N][N]) {
  U d = 1;
  for (int i = 0; i < N; i++) {
    int k = i;
    while (k < N && !A[k][i])
      k++;
    if (k == N)
      return 0;
    if (k != i) {
      std::swap(A[k], A[i]);
      d = p - d;
    }
    U a = A[i][i];
    d = mul(d, a);
    U t = p - powmod(a, p - 2);
    for (int k = i + 1; k < N; k++)
      if (A[k][i]) {
        U v = mul(A[k][i], t);
        for (int j = i + 1; j < N; j++)
          A[k][j] = ((W)v * A[i][j] + A[k][j]) % p;
      }
  }
  return d;
}
static int check(const U *polys, const U *slots, const U *expected, const U *us,
                 int m, const U *vs, int n) {
  U tmp[D][NUM] = {}, vals[NUM + 1] = {}, A[N][N];
  // Horner evaluation in u, then in v, for all 26 tests.
  // vals[NUM] supplies zero entries in the 55 by 55 matrix.
  for (int h = 0; h < m; h++) {
    memset(tmp, 0, sizeof(tmp));
    for (int i = D; i--;) {
      for (int j = 0; j < D; j++)
        for (int k = 0; k < NUM; k++)
          tmp[j][k] = ((W)tmp[j][k] * us[h] + polys[(i * D + j) * NUM + k]) % p;
    }
    for (int l = 0; l < n; l++) {
      memset(vals, 0, sizeof(vals));
      for (int j = D; j--;)
        for (int k = 0; k < NUM; k++)
          vals[k] = ((W)vals[k] * vs[l] + tmp[j][k]) % p;
      for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
          A[i][j] = vals[slots[i * N + j]];
      U d = det(A);
      if (d != expected[h * n + l]) {
        fprintf(stderr, "Mismatch at %u,%u. actual=%u, expected=%u\n", us[h],
                vs[l], d, expected[h * n + l]);
        return -1;
      }
    }
  }
  return m * n;
}

static bool read_words(std::vector<U> &a) {
  return std::fread(a.data(), sizeof(U), a.size(), stdin) == a.size();
}
int main() {
#ifdef _WIN32
  _setmode(_fileno(stdin), _O_BINARY);
#endif
  constexpr int m = 858, n = 853;
  std::vector<U> polys(D * D * NUM), slots(N * N), us(m), vs(n),
      expected(m * n);
  if (!read_words(polys) || !read_words(slots) || !read_words(us) ||
      !read_words(vs) || !read_words(expected) || std::getc(stdin) != EOF)
    return 2;
  for (U i : slots)
    if (i > NUM)
      return 3;
  for (int k = 0; k < m; k++)
    if (us[k] != 1001U + k)
      return 4;
  for (int k = 0; k < n; k++)
    if (vs[k] != 2001U + k)
      return 5;
  const auto done = check(polys.data(), slots.data(), expected.data(),
                          us.data(), m, vs.data(), n);
  if (done != m * n)
    return 1;
  std::printf("%d\n", done);
  return 0;
}
