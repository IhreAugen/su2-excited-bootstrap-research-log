// Independent fixed-point transfer for a four-link ring at time 3/2.
// All roundoff is directed. A floating square root only seeds an integer
// bracket.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using U = std::uint64_t;
using W = __uint128_t;
using Quad = std::array<int, 4>;
using Mat = std::vector<U>;
using Sparse = std::vector<std::vector<std::pair<int, U>>>;
constexpr int cut = 112;
constexpr int bits = 52;
constexpr U scale = U(1) << bits;
constexpr int folds = 8;
constexpr int dyad = 1 << folds;
constexpr int degree = 18;
// Two integer coefficients in units 1/100000. The original run uses
// time=magnetic=1.5. Change only the evolution times, not the cutoff.
constexpr U unit = 100000;
static U time_units = 150000;
static U magnetic_units = 150000;
static bool report_two = false;

static void require(bool ok) {
  if (!ok)
    throw std::runtime_error("fixed-point certificate failure");
}
static U divide(W v, U n, bool hi) {
  W q = v / n + (hi && v % n != 0);
  require(q <= UINT64_MAX);
  return U(q);
}
static U grid(W v, bool hi) {
  return U(v >> bits) + (hi && (v & (scale - 1)) != 0);
}
static int q(int a) { return a * (a + 2); }
static bool triangle(int a, int b, int c) {
  return (a + b + c) % 2 == 0 && std::abs(a - b) <= c && c <= a + b;
}
static bool representative(const Quad &l) {
  for (int i = 0; i < 4; i++)
    for (int d : {1, 3}) {
      Quad v;
      for (int j = 0; j < 4; j++)
        v[j] = l[(i + j * d) % 4];
      if (v < l)
        return false;
    }
  return true;
}
// Generate links by successively coupling to the external representations.
static void chain(const Quad &l, int i, int budget, Quad &v,
                  std::vector<Quad> &out) {
  if (i == 4) {
    if (triangle(v[3], l[3], v[0]))
      out.push_back(v);
    return;
  }
  int lo = i ? std::abs(v[i - 1] - l[i - 1]) : 0;
  int hi = i ? v[i - 1] + l[i - 1] : 9;
  for (int x = lo; x <= hi && q(x) <= budget; x += (i ? 2 : 1)) {
    v[i] = x;
    chain(l, i + 1, budget - q(x), v, out);
  }
}
// Product of the four factored triangle numerators, over 4^5 times
// the product of all input and output representation dimensions.
static U coupling(const Quad &a, const Quad &b, const Quad &l, bool up) {
  U num = 1, den = 1024;
  for (int k = 0; k < 4; k++) {
    int j = (k + 1) % 4, x = a[k] + 1, y = a[j] + 1, z = l[k] + 1;
    int step = b[k] - a[k];
    require(std::abs(step) == 1);
    int u = step == b[j] - a[j] ? (x + y + step - z) * (x + y + step + z)
                                : (z - x + y - step) * (z + x - y + step);
    require(u >= 0 && u <= 441);
    num *= u;
    den *= x * (b[k] + 1);
  }
  require(num <= den && den < (U(1) << 39));
  W A = W(num) << 88;
  U root = U(std::sqrt((long double)(A / den)));
  require(root < (U(1) << 44) + 2);
  while (W(root) * root * den > A)
    --root;
  while (W(root + 1) * (root + 1) * den <= A)
    ++root;
  require(W(root) * root * den <= A && W(root + 1) * (root + 1) * den > A);
  if (up && W(root) * root * den != A)
    ++root;
  return root << (bits - 44);
}
// Enclose exp(-28*time/256) via 18 alternating Taylor terms and the next one.
static U dec(bool up) {
  U lo = scale, hi = scale, ans = scale;
  for (int j = 1; j <= degree + 1; j++) {
    lo = divide(W(lo) * 28 * time_units, unit * dyad * j, false);
    hi = divide(W(hi) * 28 * time_units, unit * dyad * j, true);
    if (j % 2) {
      if (j <= degree || !up)
        ans -= up ? lo : hi;
    } else
      ans += up ? hi : lo;
  }
  require(ans < scale && ans > scale / 2);
  return ans;
}
// Taylor series in a shifted, entrywise nonnegative matrix of row norm <= 1/2.
static Mat exponential(const Sparse &A, bool up) {
  const int n = int(A.size());
  require(n >= 1 && n <= 256);
  Mat x(n * n), y(n * n);
  for (int i = 0; i < n; i++) {
    x[i * (n + 1)] = scale;
    W row = 0;
    for (auto p : A[i])
      row += p.second;
    require(row <= scale / 2);
  }
  for (int step = degree; step >= 1; step--) {
    for (int i = 0; i < n; i++) {
      W v[256] = {};
      for (auto [k, u] : A[i])
        for (int j = 0; j < n; j++)
          v[j] += W(u) * x[k * n + j];
      for (int j = 0; j < n; j++) {
        U z = grid(v[j], up);
        y[i * n + j] = (z + (up ? step - 1 : 0)) / step + (i == j ? scale : 0);
        require(y[i * n + j] <= 2 * scale);
      }
    }
    x.swap(y);
  }
  // The omitted sum is bounded by 2*2^(-19)/19! < 2^(-52).
  U f = dec(up);
  for (U &z : x)
    z = grid(W(z + int(up)) * f, up);
  for (int step = 0; step < folds; step++) {
    // The exact matrix is symmetric; even if rounding breaks symmetry,
    // row products enclose its square by positivity. At most 256
    // summands of size (32 * 2^52)^2 leave at least five spare bits.
    require(*std::max_element(x.begin(), x.end()) <= 32 * scale);
    for (int i = 0; i < n; i++)
      for (int j = 0; j <= i; j++) {
        W w = 0;
        for (int k = 0; k < n; k++)
          w += W(x[i * n + k]) * x[j * n + k];
        require(w < (W(1) << 115));
        y[i * n + j] = y[j * n + i] = grid(w, up);
      }
    x.swap(y);
  }
  return x;
}
static U thermal(const std::vector<Quad> &ns, const Sparse &T, int v, int shift,
                 bool up) {
  const int n = int(ns.size());
  Sparse A(n);
  for (int i = 0; i < n; i++) {
    int a = 0, b = 0;
    for (int x : ns[i]) {
      a += q(x);
      b += q(x + 1);
    }
    int d = cut - a + (b > cut ? shift : 0);
    require(d >= 0);
    A[i].emplace_back(i,
                      divide(W(d) * scale * time_units, 4 * unit * dyad, up));
    if (v)
      for (auto [j, k] : T[i])
        A[i].emplace_back(j,
                          divide(W(k) * magnetic_units * v, unit * dyad, up));
  }
  Mat x = exponential(A, up);
  W z = 0;
  for (int i = 0; i < n; i++)
    z += x[i * n + i];
  require(z < 64 * scale);
  return U(z);
}
static void record(const Quad &l) {
  Quad v;
  std::vector<Quad> ns;
  chain(l, 0, cut, v, ns);
  if (ns.empty())
    return;
  const int n = int(ns.size());
  Sparse low(n), high(n);
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++) {
      bool valid = true;
      for (int a = 0; a < 4; a++)
        if (std::abs(ns[i][a] - ns[j][a]) != 1)
          valid = false;
      if (!valid)
        continue;
      U a = coupling(ns[i], ns[j], l, false);
      U b = coupling(ns[j], ns[i], l, true);
      require(a <= b && b - a <= U(1) << (bits - 44));
      for (auto [k, r] : {std::pair{i, j}, std::pair{j, i}}) {
        low[k].emplace_back(r, a);
        high[k].emplace_back(r, b);
      }
    }
  for (auto a : l)
    std::cout << a << ' ';
  std::cout << n;
  for (bool up : {false, true}) {
    auto &T = up ? high : low;
    U free = thermal(ns, T, 0, 0, up);
    U two = thermal(ns, T, 2, 3, up);
    U pos = 3 * free + 4 * two + thermal(ns, T, 4, 12, up);
    U cost = 8 * thermal(ns, up ? low : high, 2, 0, !up);
    if (up)
      require(pos >= cost);
    std::cout << ' ' << pos << ' ' << (pos > cost ? pos - cost : 0);
    if (report_two)
      std::cout << ' ' << 8 * two;
  }
  std::cout << '\n';
}
int main(int argc, char **argv) {
  report_two = argc == 4 && std::string(argv[3]) == "--two";
  require(argc == 1 || argc == 3 || report_two);
  if (argc >= 3) {
    time_units = std::stoull(argv[1]);
    magnetic_units = std::stoull(argv[2]);
    require(magnetic_units > 0 && magnetic_units <= time_units &&
            time_units <= 3 * unit);
  }
  for (int a = 0; a <= 13; a++)
    for (int b = a; b <= 13; b++)
      for (int c = a; c <= 13; c++)
        for (int d = a; d <= 13; d++) {
          Quad l = {a, b, c, d};
          if ((a + b + c + d) % 2 == 0 && representative(l))
            record(l);
        }
}
