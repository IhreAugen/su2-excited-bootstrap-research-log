// Deterministic proposal only. Positive inputs are fixed-point integers.
// The two certificates read its output and do not assume convergence.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>
using Wide = __int128;
using Int = int64_t;
constexpr Int scale = 1000000000000;
constexpr Int amplitude = 10000;
struct Bond {
  int neighbor, type;
  Int value;
};
struct Row {
  Int p, n;
  std::vector<Bond> terms;
};
Int small(Wide x, Int limit) {
  if (x < 0 || x > limit)
    throw std::overflow_error("proposal range");
  return static_cast<Int>(x);
}
int main() {
  std::ios::sync_with_stdio(false);
  std::cin.tie(nullptr);
  int count, rounds;
  Int eta;
  if (!(std::cin >> count >> eta >> rounds) || count <= 0 || eta < 0 ||
      eta > amplitude || rounds < 1)
    return 2;
  std::vector<Row> rows(count);
  std::vector<Int> x(count), y(count), a(count), b(count), d(count);
  for (int i = 0; i < count; i++) {
    auto &r = rows[i];
    int len;
    if (!(std::cin >> x[i] >> y[i] >> r.p >> r.n >> len) || len < 0 ||
        len > 50000 || r.p <= 0 || r.n <= 0)
      return 3;
    small(x[i], 10 * scale);
    small(y[i], x[i]);
    r.terms.resize(len);
    for (auto &t : r.terms) {
      if (!(std::cin >> t.neighbor >> t.type >> t.value) || t.neighbor < 0 ||
          t.neighbor >= count || t.type < 0 || t.type > 2)
        return 4;
      small(t.value, 100000 * scale);
    }
  }
  // Per row < 50001 * 10^17 * 10^13 < 10^35. Form eta*z/10000
  // on a quotient and remainder to avoid carrying four extra digits.
  for (int l = 0; l < rounds; l++) {
    for (int j = 0; j < count; j++)
      d[j] = x[j] - eta * y[j] / amplitude;
    for (int i = 0; i < count; i++) {
      Wide u = 0, v = 0, z = 0, g = 0;
      const auto &r = rows[i];
      for (auto t : r.terms) {
        const int j = t.neighbor;
        const Wide w = t.value;
        if (t.type == 0) {
          u += w * x[j];
          v += w * y[j];
        }
        if (t.type == 1)
          z += w * d[j];
        if (t.type == 2)
          g += w * (x[j] - y[j]);
      }
      auto reduced = (z / amplitude) * eta + (z % amplitude) * eta / amplitude;
      a[i] = small((u + z + g + Wide(scale) * 1000000) / r.p, 10 * scale);
      b[i] = small(std::min<Wide>(a[i], (v + reduced + g) / r.n), a[i]);
      if (!a[i])
        return 5;
    }
    x.swap(a);
    y.swap(b);
  }
  for (int i = 0; i < count; i++)
    std::cout << x[i] << ':' << y[i] << ' ';
  std::cout << '\n';
}
