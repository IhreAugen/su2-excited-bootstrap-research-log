// Upper contraction of the six square weights at eight vertex nodes.
// X and Y are antipodes. The other six vertices have order a,b,c,A,B,C.
// All ten patterns, up to permutations and reflections of the cube, are
// checked.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using U = std::uint64_t;
using W = __uint128_t;
using Entry = std::array<U, 2>;
using Totals = std::array<W, 10>;
constexpr int grid = 22, mass = 31, leg = 23;
constexpr int max_nodes = 16;
int n;
bool along_c;
U wt[max_nodes];
std::vector<Entry> rows;
std::array<int, 10> front, back;
void require(bool b) {
  if (!b)
    throw std::runtime_error("cube contraction");
}

static W shift(W v, int q) { return (v >> q) + ((v & ((W(1) << q) - 1)) != 0); }
static const Entry *line(int a, int c, int b) {
  return &rows[((a * n + c) * n + b) * n];
}
// A star from x to a,b,c meets their three common neighbours C,A,B.
// Weights are rounded up to 2^-23 only after summing over x.
static std::array<U, 8> star(int a, int b, int c, int A, int B, int C) {
  // With --along-c, both faces through the xc edge have the other
  // (unflipped) transverse neighbour in the first slot, x in the last.
  auto u = line(b, A, c), v = along_c ? line(a, B, c) : line(c, B, a);
  auto w = line(a, C, b);
  std::array<W, 8> s{};
  for (int x = 0; x < n; x++) {
    // Each 2^-22 input is below 2^30 in grid units. With total
    // mass <2^32 the unreduced sums are below 2^122.
    for (int i = 0; i < 2; i++) {
      W p = W(wt[x]) * u[x][i];
      for (int j = 0; j < 2; j++) {
        W q = p * v[x][j];
        s[i + 2 * j] += q * w[x][0];
        s[i + 2 * j + 4] += q * w[x][1];
      }
    }
  }
  std::array<U, 8> out;
  for (int i = 0; i < 8; i++) {
    W y = shift(s[i], 3 * grid + mass - leg);
    require(y < (W(1) << 47));
    out[i] = U(y);
  }
  return out;
}
template <int depth> static Totals integrate(std::array<int, 6> &u) {
  Totals r{};
  if constexpr (depth == 6) {
    auto x = star(u[0], u[1], u[2], u[3], u[4], u[5]);
    auto y = star(u[3], u[4], u[5], u[0], u[1], u[2]);
    for (int i = 0; i < 10; i++)
      r[i] = W(x[front[i]]) * y[back[i]];
  } else {
    for (int j = 0; j < n; j++) {
      u[depth] = j;
      auto t = integrate<depth + 1>(u);
      for (int i = 0; i < 10; i++) {
        require(t[i] < (W(1) << 96));
        r[i] += t[i] * wt[j];
      }
    }
    for (auto &t : r)
      t = shift(t, mass);
  }
  return r;
}
static void print(W t) {
  if (t >= 10)
    print(t / 10);
  std::cout << char('0' + int(t % 10));
}
int main(int argc, char **argv) {
  along_c = argc == 2 && std::string(argv[1]) == "--along-c";
  require(argc == 1 || along_c);
  require(bool(std::cin >> n) && n > 0 && n <= max_nodes);
  U wsum = 0;
  for (int i = 0; i < n; i++) {
    require(bool(std::cin >> wt[i]) && wt[i] < (U(1) << mass));
    wsum += wt[i];
  }
  require(wsum >= (U(1) << mass) && wsum < (U(1) << 32));
  rows.resize(n * n * n * n);
  for (auto &z : rows)
    for (auto &b : z)
      require(bool(std::cin >> b) && b < (U(1) << 30));
  int k = 0;
  // First l opposite pairs both odd, next h pairs mixed, remaining both even.
  for (int l = 0; l <= 3; l++)
    for (int h = 0; h <= 3 - l; h++) {
      front[k] = (1 << (l + h)) - 1;
      back[k] = (1 << l) - 1;
      k++;
    }
  require(k == 10);
  std::array<int, 6> v;
  auto res = integrate<0>(v);
  for (int i = 0; i < 10; i++) {
    print(res[i]);
    std::cout << '\n';
  }
}
