// Proposal generator only. A separate checker verifies the actual forests.
// DP keys are initial segments of the vertex order.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;

constexpr int n = 18, states = 1 << n;
using Mask = uint64_t;
int at[n][12], norm[12], a[12], b[12], room[64];
vector<int> dep[12];
uint16_t first[states][n];
struct entry {
  int value;
  uint64_t copies;
};
struct step_t {
  int gain, j, target;
};
using Table = array<entry, 4096>;
Table *tables[4096];

int move_v(int v, int i) {
  int d = i / 2, period = d ? 3 : 2,
      h = d == 0   ? 9
          : d == 1 ? 3
                   : 1,
      t = v / h % period;
  return v + ((t + (i % 2 ? period - 1 : 1)) % period - t) * h;
}
void init() {
  int u = 0;
  for (int e = 0; e < 6; e++)
    for (int f = e + 1; f < 6; f++)
      if (e / 2 != f / 2) {
        a[u] = e;
        b[u] = f;
        norm[u] = 3 - e / 2 - f / 2;
        u++;
      }
  for (int m = 1; m < 64; m++) {
    room[m] = 8 * (__builtin_popcount(m) - 1);
    for (int i = 0; i < 12; i++)
      if ((m >> a[i] & 1) && (m >> b[i] & 1)) {
        room[m] -= 2;
        dep[i].push_back(m);
      }
  }
  for (int v = 0; v < n; v++) {
    int h[12] = {};
    for (int i = 0; i < 12; i++) {
      int w = v;
      if (a[i] % 2)
        w = move_v(w, a[i]);
      if (b[i] % 2)
        w = move_v(w, b[i]);
      at[v][i] = 3 * w + norm[i];
      h[i] = (1 << move_v(v, a[i])) | (1 << move_v(v, b[i])) |
             (1 << move_v(move_v(v, a[i]), b[i]));
    }
    for (int p = 0; p < states; p++)
      if (!(p >> v & 1))
        for (int i = 0; i < 12; i++)
          if (!(p & h[i]))
            first[p][v] |= 1 << i;
  }
}
Table *choices(int odd) {
  if (tables[odd])
    return tables[odd];
  Table *t = tables[odd] = new Table;
  vector<step_t> order;
  for (int j = 0; j < 12; j++)
    for (int k = 0; k < 6; k++) {
      constexpr int evenGain[6] = {8, 4, 2, 2, 1, 1};
      constexpr int oddGain[6] = {60, 60, 30, 30, 30, 30};
      order.push_back({((odd >> j) & 1) ? oddGain[k] : evenGain[k], j, k + 3});
    }
  stable_sort(order.begin(), order.end(),
              [](step_t x, step_t y) { return x.gain > y.gain; });
  for (int m = 0; m < 4096; m++) {
    int spare[64];
    copy(room, room + 64, spare);
    int s = 0;
    int copies[12];
    fill(copies, copies + 12, 2);
    for (auto e : order) {
      if (!(m >> e.j & 1) || copies[e.j] + 1 != e.target)
        continue;
      bool ok = true;
      for (int k : dep[e.j])
        if (spare[k] <= 0) {
          ok = false;
          break;
        }
      if (!ok)
        continue;
      s += e.gain;
      copies[e.j]++;
      for (int k : dep[e.j])
        spare[k]--;
    }
    uint64_t code = 0;
    for (auto x : copies)
      code = 10 * code + x;
    (*t)[m] = {s, code};
  }
  return t;
}
int main() {
  init();
  Mask S;
  int mult;
  vector<uint32_t> best(states);
  while (cin >> S >> mult) {
    Table *t[n];
    for (int v = 0; v < n; v++) {
      int odd = 0;
      for (int j = 0; j < 12; j++)
        odd |= ((S >> at[v][j]) & 1) << j;
      t[v] = choices(odd);
    }
    // Find the best next vertex for each set of used sites.
    best[states - 1] = 0;
    for (int m = states - 2; m >= 0; m--) {
      uint32_t res = 0;
      for (int h = (states - 1) ^ m; h; h &= h - 1) {
        int v = __builtin_ctz(h), next = m | (1 << v);
        uint32_t gain = (*t[v])[first[m][v]].value;
        uint32_t alt = (gain << 5) + (best[next] & ~31u) + v;
        res = max(res, alt);
      }
      best[m] = res;
    }
    cout << S << " " << mult;
    for (int m = 0; m != states - 1;) {
      int v = best[m] & 31;
      cout << " " << v << " " << (*t[v])[first[m][v]].copies;
      m |= 1 << v;
    }
    cout << '\n' << flush;
  }
  for (auto p : tables)
    delete p;
}
