// Three pairs of columns and two individual columns. The first and
// second coordinates of each column are the two x slices.
// All upward products are rounded independently. There are no floating
// point operations and the contraction does not assume the input is PSD.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>

using U = std::uint64_t;
using W = __uint128_t;
constexpr int bits = 32;
constexpr U one = U(1) << bits;
constexpr int limit = 144;
void must(bool b) {
  if (!b)
    throw std::runtime_error("index, sample or magnitude");
}
W up(W v) { return (v >> bits) + ((v & (one - 1)) != 0); }
U prod(U a, U b) {
  W v = up(W(a) * b);
  must(v < (W(1) << 64));
  return U(v);
}
int n, d;
using Mat = std::array<std::array<U, limit>, limit>;
Mat S, T, R, H, G, X, Y, Z;
std::vector<U> w;
int flip(int i) { return (i % n) * n + i / n; }

void check() {
  U mass = 0;
  for (int i = 0; i < d; i++) {
    mass += w[i];
    must(w[i] == w[flip(i)] && w[i] == w[d - 1 - i]);
    for (int j = 0; j < d; j++) {
      must(S[i][j] == S[j][i] && S[i][j] == S[flip(i)][flip(j)] &&
           S[i][j] == S[d - 1 - i][d - 1 - j]);
      // R(ab,ij) = Y(a0 b0, i0 j0) Y(a1 b1, i1 j1).
      must(Y[i][j] == Y[j][i] && Y[i][j] == Y[flip(i)][flip(j)] &&
           Y[i][j] == Y[d - 1 - i][d - 1 - j]);
    }
  }
  must(one <= mass && mass < one + one / 100);
}
void mult(const Mat &A, const Mat &B, Mat &C) {
  // C = A * B^t. At most 144 products with both entries < 2^59.
  for (int i = 0; i < d; i++) {
    for (int j = 0; j < d; j++) {
      W z = 0;
      for (int k = 0; k < d; k++)
        z += W(A[i][k]) * B[j][k];
      W y = up(z);
      must(y < (W(1) << 59));
      C[i][j] = U(y);
    }
  }
}

W middle(int i, int j) {
  std::array<U, limit> v;
  for (int y = 0; y < d; y++) {
    W z = 0;
    for (int r = 0; r < d; r++)
      z += W(T[y][r]) * prod(S[i][r], S[j][r]);
    must(up(z) < one * (1 << 16));
    v[y] = U(up(z));
  }
  for (int a = 0; a < d; a++)
    for (int b = 0; b < d; b++) {
      R[a][b] = prod(Y[a / n * n + b / n][i / n * n + j / n],
                     Y[a % n * n + b % n][i % n * n + j % n]);
      X[b][a] = prod(R[a][b], S[a][b]);
      Z[a][b] = prod(S[a][b], v[b]);
      must(X[b][a] < (U(1) << 59) && Z[a][b] < (U(1) << 59));
    }
  // G(a,b) sums over the chain through 6 and 7.
  mult(T, Z, G);
  // H(a,b) sums over c,d. X is stored transposed for the first product.
  mult(T, X, Z);
  mult(Z, T, H);
  W sum = 0;
  for (int a = 0; a < d; a++)
    for (int b = 0; b < d; b++) {
      U y = prod(prod(prod(w[a], w[b]), R[a][b]), G[a][b]);
      // Up to 144^2 additions below 2^(64+59-32).
      sum += up(W(y) * H[a][b]);
    }
  // Check explicitly before multiplying by the two remaining weights.
  must(sum < (W(1) << 90));
  return up(sum * prod(w[i], w[j]));
}

void emit(W v) {
  if (v >= 10)
    emit(v / 10);
  std::cout << int(v % 10);
}

int main() {
  must(bool(std::cin >> n) && n >= 2 && n <= 12);
  d = n * n;
  std::vector<U> q(n);
  for (U &v : q)
    must(bool(std::cin >> v) && v <= one);
  for (int i = 0; i < d; i++)
    w.push_back(prod(q[i / n], q[i % n]));
  for (int i = 0; i < d; i++)
    for (int j = 0; j < d; j++) {
      must(bool(std::cin >> S[i][j] >> Y[i][j]) && S[i][j] < 32 * one &&
           Y[i][j] < 32 * one);
      T[i][j] = prod(w[j], S[i][j]);
    }
  check();
  W total = 0;
  int used = 0, count = 0;
  for (int i = 0; i < d; i++)
    for (int j = 0; j < d; j++) {
      std::set<int> orb;
      for (auto a : {0, 1})
        for (auto b : {0, 1})
          for (auto c : {0, 1}) {
            int x = a ? j : i, y = a ? i : j;
            if (b) {
              x = flip(x);
              y = flip(y);
            }
            if (c) {
              x = d - 1 - x;
              y = d - 1 - y;
            }
            orb.insert(x * d + y);
          }
      if (*orb.begin() != i * d + j)
        continue;
      W term = middle(i, j);
      must(term < (W(1) << 94));
      total += orb.size() * term;
      used += int(orb.size());
      count++;
    }
  must(used == d * d);
  std::cout << count << ' ';
  emit(total);
  std::cout << '\n';
}
