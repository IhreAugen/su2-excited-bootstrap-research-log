// Cross-check the 2x2x2 electric graph. The independent incidence,
// permutations and highest-weight table are supplied by inputs.py.
// We compare every transition and both corner lists, row by row.
#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using I = long long;
using Wide = __int128;
using Label = array<unsigned char, 24>;
using Four = array<int, 4>;
using Key = array<int, 3>;
using Poly = array<I, 6>;
using Old = array<I, 7>;
constexpr I unit = 1000000000;
static void need(bool b, const char *where) {
  if (!b)
    throw runtime_error(where);
}

struct Lines {
  ifstream f;
  string line;
  array<I, 60> a{};
  int n = 0;
  explicit Lines(const char *name) : f(name) { need(bool(f), "input"); }
  bool read() {
    if (!getline(f, line)) {
      need(f.eof() && !f.bad(), "read");
      return false;
    }
    auto p = line.data();
    auto end = p + line.size();
    n = 0;
    while (p < end) {
      need(n < int(a.size()), "fields");
      auto r = from_chars(p, end, a[n++]);
      need(r.ec == errc() && (r.ptr == end || *r.ptr == ' '), "integer");
      if (r.ptr == end)
        break;
      p = line.data() + (r.ptr - line.data()) + 1;
    }
    need(n != 0, "empty line");
    return true;
  }
};

static int images[8][48][24], endpoints[24][2], legs[8][6];
struct Face {
  Four path, sites;
};
static Face faces[24];
struct Fraction {
  int p, q;
};
static Fraction ratios[1 << 20];
int slot(int a, int b, Four r, int s, int t) {
  int k = 8 * a + b;
  for (int i : r)
    k = 8 * k + i;
  return 4 * k + 2 * s + t;
}
static void tables(const char *name) {
  ifstream f(name);
  for (auto &group : images)
    for (auto &p : group)
      for (int &i : p)
        f >> i;
  for (auto &pair : endpoints)
    for (int &i : pair)
      f >> i;
  for (auto &row : legs)
    for (int &i : row)
      f >> i;
  for (auto &b : faces) {
    for (int &i : b.path)
      f >> i;
    for (int &i : b.sites)
      f >> i;
  }
  need(bool(f), "incidence");
  int a, b, s, t, p, q;
  while (f >> a) {
    Four r{};
    f >> b;
    for (int &i : r)
      f >> i;
    f >> s >> t >> p >> q;
    int k = slot(a, b, r, s, t);
    need(bool(f) && k >= 0 && k < (1 << 20) && ratios[k].q == 0 && p >= 0 &&
             p < 4096 && q > 0 && q < 4096,
         "channel");
    ratios[k] = {p, q};
  }
  need(f.eof(), "table end");
}

// Compare the complete spin tuple, picking the largest lexicographically
// after sending a maximum-incidence vertex to the origin. In a tie, all
// maximizers of the label map that vertex to the same group of vertices.
static Label canonical(const Label &w, int *size = nullptr) {
  int r[8]{};
  for (int e = 0; e < 24; ++e)
    for (int x : endpoints[e])
      r[x] += w[e];
  int best = *max_element(r, r + 8), mult = 0;
  Label z{};
  for (int x = 0; x < 8; ++x)
    if (r[x] == best)
      for (auto &p : images[x]) {
        int j = 0;
        while (j < 24 && w[p[j]] == z[j])
          ++j;
        if (j == 24) {
          ++mult;
          continue;
        }
        if (w[p[j]] < z[j])
          continue;
        for (; j < 24; ++j)
          z[j] = w[p[j]];
        mult = 1;
      }
  if (size) {
    need(mult > 0 && 384 % mult == 0, "stabilizer");
    *size = 384 / mult;
  }
  return z;
}
struct Hash {
  size_t operator()(const Label &w) const {
    return hash<string_view>{}(
        string_view(reinterpret_cast<const char *>(w.data()), 24));
  }
};
static I dimension(const Label &w, int x) {
  array<int, 6> key{};
  for (int j = 0; j < 6; ++j)
    key[j] = w[legs[x][j]];
  sort(key.begin(), key.end());
  static map<array<int, 6>, I> cache;
  auto it = cache.find(key);
  if (it != cache.end())
    return it->second;
  // The singlet multiplicity is the weight-zero coefficient
  // minus the weight-two coefficient of the SU(2) character product.
  array<I, 60> r{};
  r[0] = 1;
  int length = 0;
  for (int k : key) {
    array<I, 60> y{};
    for (int i = 0; i <= length; ++i)
      for (int j = 0; j <= k; ++j)
        y[i + j] += r[i];
    length += k;
    r = y;
  }
  need(length % 2 == 0, "odd degree");
  I m = r[length / 2] - r[length / 2 + 1];
  need(m > 0, "singlet");
  return cache[key] = m;
}

struct Census {
  map<Key, pair<I, I>> seen, ref;
  explicit Census(bool neutral) {
    ifstream f("census.txt");
    int s, h, k;
    I a, d;
    while (f >> s >> h >> k >> a >> d) {
      need(s >= 0 && s < 8 && (!neutral || !s), "census sector");
      auto &p = ref[{__builtin_popcount(s), h, k}];
      p.first += a;
      p.second += d;
    }
    need(f.eof() && !ref.empty(), "census");
  }
  void add(int s, int q, int k, int m, I d) {
    auto &p = seen[{__builtin_popcount(s), q, k}];
    p.first += m;
    p.second += d * m;
  }
  void check() {
    need(seen == ref, "census equality");
    I n[4]{}, d[4]{};
    for (auto [key, v] : seen) {
      n[key[0]] += v.first;
      d[key[0]] += v.second;
    }
    for (int a = 0; a < 4; ++a)
      if (n[a])
        cout << "flux weight " << a << " labels " << n[a] << " dimension "
             << d[a] << "\n";
  }
};

static I ceilnorm(Wide p, Wide q) {
  need(p > 0 && q > 0 && p <= q, "squared norm");
  // p < 4096^4 and p*unit^2 < 2^108.
  p *= Wide(unit) * unit;
  I a = sqrt(static_cast<long double>(p) / q);
  while (Wide(a) * a * q < p)
    ++a;
  while (a && Wide(a - 1) * (a - 1) * q >= p)
    --a;
  need(a > 0 && a <= unit && Wide(a - 1) * (a - 1) * q < p &&
           p <= Wide(a) * a * q,
       "rounding");
  return a;
}

struct Graph {
  unordered_map<Label, int, Hash> index;
  vector<Label> low;
  vector<unsigned char> touched;
  Lines graph{"graph.txt"}, polar{"pc.txt"}, angles{"corners.txt"};
  int n, N, E;
  I hits = 0, pieces = 0, old = 0;
  void labels(int cut, bool neutral) {
    Census census(neutral);
    need(graph.read() && graph.n == 4, "dimensions");
    n = graph.a[0];
    N = graph.a[1];
    E = graph.a[2];
    need(0 < n && n < N && graph.a[3] == unit && E > 0, "graph header");
    touched.resize(N);
    index.reserve(N);
    for (int j = 0; j < N; ++j) {
      auto &row = graph.a;
      need(graph.read() && graph.n >= 5 && row[0] == j && row[4] == graph.n - 5,
           "number");
      Label w{};
      for (int k = 5; k < graph.n; ++k) {
        need(row[k] >= 0 && row[k] < 24 && (k == 5 || row[k - 1] <= row[k]),
             "word");
        need(++w[row[k]] <= 9, "spin");
      }
      int s = 0, q = 0, m = 0;
      for (int e = 0; e < 24; ++e) {
        q += w[e] * (w[e] + 2);
        if ((w[e] & 1) && endpoints[e][0] > endpoints[e][1])
          s ^= 1 << (e % 3);
      }
      need((j < n) == (q <= cut) && q == row[3] && s == row[2] &&
               (!neutral || s == 0),
           "sector");
      I dim = 1;
      for (int x = 0; x < 8; ++x)
        dim *= dimension(w, x);
      Label key = canonical(w, &m);
      need(row[1] == m && index.emplace(key, j).second, "orbit coverage");
      if (j < n) {
        low.push_back(w);
        census.add(s, q, row[4], m, dim);
      }
    }
    census.check();
    cout << "orbits " << n << " total " << N << " bonds " << E << endl;
  }
  void lift(int id, map<int, I> &col, vector<Poly> &pc, vector<Old> &corner) {
    const auto &w = low[id];
    for (auto face : faces) {
      auto u = face.path;
      auto sites = face.sites;
      int mandatory = 0;
      Fraction f[4][2][2]{};
      int tag[4]{}, a[4]{}, b[4]{};
      for (int j = 0; j < 4; ++j) {
        int x = sites[j], left = u[(j + 3) % 4], right = u[j];
        if (!w[right])
          mandatory |= 1 << j;
        Four rest{};
        int m = 0;
        vector<pair<int, int>> active;
        for (int e : legs[x]) {
          if (e != left && e != right)
            rest[m++] = w[e];
          if (w[e])
            active.emplace_back(w[e], e);
        }
        need(m == 4, "external");
        sort(rest.begin(), rest.end());
        for (int s = 0; s <= 1; ++s)
          for (int t = 0; t <= 1; ++t) {
            if ((!s && !w[right]) || (!t && !w[left]))
              continue;
            int k = slot(w[right], w[left], rest, s, t);
            f[j][s][t] = ratios[k];
            need(ratios[k].q > 0, "missing channel");
          }
        if (w[left] && w[right] && active.size() >= 4) {
          sort(active.begin(), active.end());
          for (int r = 0; r < int(active.size()); ++r) {
            tag[j] = tag[j] * 10 + active[r].first;
            if (active[r].second == right)
              a[j] = r;
            if (active[r].second == left)
              b[j] = r;
          }
        }
      }
      for (int mask = 0; mask < 16; ++mask) {
        if ((mask & mandatory) != mandatory)
          continue;
        Label v = w;
        Wide p = 1, q = 4;
        Poly item{};
        Old record{};
        int count = 0;
        for (int j = 0; j < 4; ++j) {
          int s = (mask >> j) & 1, t = (mask >> ((j + 3) % 4)) & 1;
          v[u[j]] = w[u[j]] + 2 * s - 1;
          const auto r = f[j][s][t];
          p *= r.p;
          q *= r.q;
          if (!p)
            break;
          if (tag[j]) {
            int l = a[j], h = b[j], c = s, d = t;
            if (l > h) {
              swap(l, h);
              swap(c, d);
            }
            int x = sites[j];
            item[2 + j] =
                x + 18LL * (4 * (36 * tag[j] + 6 * l + h) + 2 * c + d);
            if (tag[j] == 1111) {
              int mate = l == 0 ? h : 6 - l - h;
              record[3 + count++] =
                  100 * x + 10 * (mate - 1) + (2 * s + 2 * t - 2) + 2;
            }
          }
        }
        if (!p)
          continue;
        auto it = index.find(canonical(v));
        need(it != index.end(), "missing destination");
        I norm = ceilnorm(p, q);
        int dest = it->second;
        col[dest] += norm;
        touched[dest] = 1;
        ++hits;
        sort(item.begin() + 2, item.end());
        if (item[5]) {
          item[0] = dest;
          item[1] = norm;
          pc.push_back(item);
        }
        if (count) {
          record[0] = dest;
          record[1] = norm;
          record[2] = count;
          sort(record.begin() + 3, record.begin() + 3 + count);
          corner.push_back(record);
        }
      }
    }
  }
  void compare() {
    bool g = graph.read(), p = polar.read(), a = angles.read();
    int covered = 0;
    for (int i = 0; i < n; ++i) {
      map<int, I> col;
      vector<Poly> pc, actual;
      vector<Old> corner, ac;
      lift(i, col, pc, corner);
      while (g && graph.a[0] == i) {
        auto it = col.find(graph.a[1]);
        need(graph.n == 3 && it != col.end() && it->second == graph.a[2],
             "bond mismatch");
        col.erase(it);
        ++covered;
        g = graph.read();
      }
      need(col.empty(), "absent bond");
      while (p && polar.a[0] == i) {
        Poly t{};
        need(4 <= polar.n && polar.n <= 7, "pc width");
        copy(polar.a.begin() + 1, polar.a.begin() + polar.n, t.begin());
        sort(t.begin() + 2, t.end());
        actual.push_back(t);
        ++pieces;
        p = polar.read();
      }
      while (a && angles.a[0] == i) {
        Old t{};
        int b = angles.a[3];
        need(1 <= b && b <= 4 && angles.n == 4 + 3 * b, "corners");
        copy(angles.a.begin() + 1, angles.a.begin() + 4, t.begin());
        for (int j = 0; j < b; ++j) {
          I *x = angles.a.data() + 4 + 3 * j;
          t[3 + j] = 100 * x[0] + 10 * x[1] + x[2] + 2;
        }
        sort(t.begin() + 3, t.begin() + 3 + b);
        ac.push_back(t);
        ++old;
        a = angles.read();
      }
      sort(pc.begin(), pc.end());
      sort(actual.begin(), actual.end());
      sort(corner.begin(), corner.end());
      sort(ac.begin(), ac.end());
      need(pc == actual && corner == ac, "corner mismatch");
    }
    need(!g && !p && !a && covered == E &&
             find(touched.begin() + n, touched.end(), 0) == touched.end(),
         "coverage");
    cout << "directed plaquette steps " << hits << " polar " << pieces
         << " corners " << old << endl;
  }
};

int main(int argc, char **argv) try {
  need(argc == 4, "usage: audit TABLE WIDTH NEUTRAL");
  int cut = stoi(argv[2]);
  need(12 <= cut && cut <= 76, "supported range");
  tables(argv[1]);
  Graph g;
  g.labels(cut, stoi(argv[3]));
  g.compare();
  cout << "PASS complete labelled graph and angular tapes\n";
  return 0;
} catch (const exception &e) {
  cerr << e.what() << "\n";
  return 2;
}
