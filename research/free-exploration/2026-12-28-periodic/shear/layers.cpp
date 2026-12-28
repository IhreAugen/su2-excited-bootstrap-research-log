// Different contraction for the free census. First build one 3x3 layer,
// then apply the nine double links and pair with a second copy of the layer.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using U = std::uint64_t;
constexpr int cap = 60;
using Dict = std::unordered_map<U, U>;
constexpr U mask = (U(1) << 36) - 1;
struct Cell {
    U word;
    int q, n;
    explicit Cell(U key) : word(key & mask), q((key >> 36) & 255), n(key >> 44) {}
    int spin(int i) const { return int((word >> (4 * i)) & 15); }
    int weight(int a, int b) const {
        int z = 0;
        for (int i = a; i < b; ++i)
            z += spin(i);
        return z;
    }
    void put(int i, int a) {
        if (a < 0 || a >= 16)
            throw std::runtime_error("spin field");
        word = (word & ~(U(15) << (4 * i))) | (U(a) << (4 * i));
    }
    U code() const { return word | (U(q) << 36) | (U(n) << 44); }
};
void add(U &v, U a, U b = 1) {
    if (a && (UINT64_MAX - v) / a < b)
        throw std::runtime_error("dimension overflow");
    v += a * b;
}
int energy(int n) { return n * (n + 2); }

void inside(Dict &T, int i, int j, int done) {
    Dict out;
    for (auto [key, c] : T) {
        Cell x(key);
        int u = x.spin(i), v = x.spin(j);
        int rest = x.weight(0, 9) - u - v;
        for (int s = 0; x.q + energy(s) <= cap; ++s) {
            int e = x.q + energy(s);
            for (int a = std::abs(u - s); a <= std::min(10, u + s); a += 2) {
                for (int b = std::abs(v - s); b <= std::min(10, v + s); b += 2) {
                    const int required = rest + a + b;
                    if (e + 3 * ((required + 1) / 2) > cap)
                        break;
                    Cell y = x;
                    y.q = e;
                    y.n += s;
                    y.put(i, a);
                    y.put(j, b);
                    // A vertex whose four in-plane edges have already been
                    // processed can lose its index only at its own double link.
                    int closed = 0, open = 0;
                    for (int h = 0; h < 9; ++h) {
                        if ((done >> h) & 1)
                            closed += y.spin(h);
                        else
                            open += y.spin(h);
                    }
                    if (e + 3 * (closed + (open + 1) / 2) <= cap)
                        add(out[y.code()], c);
                }
            }
        }
    }
    T.swap(out);
}

Dict layer() {
    Dict T = {{0, 1}};
    int left[9] = {4, 4, 4, 4, 4, 4, 4, 4, 4}, done = 0;
    // The three row triangles and the three column triangles have disjoint edges.
    for (int v = 0; v < 9; ++v) {
        for (int d = 0; d < 2; ++d) {
            int w = d == 0 ? 3 * (v / 3) + (v + 1) % 3 : (v + 3) % 9;
            for (int i : {v, w})
                if (--left[i] == 0)
                    done |= 1 << i;
            inside(T, v, w, done);
            std::cerr << "layer " << v << " " << d << " " << T.size() << "\n";
        }
    }
    if (done != 511)
        throw std::runtime_error("unfinished layer");
    return T;
}

void vertical(Dict &T, int i) {
    // At site i, expand chi_m chi_n on each end independently. The
    // two edge labels are ordered even when their sum is fixed.
    Dict out;
    for (auto [key, c] : T) {
        Cell x(key);
        int a = x.spin(i);
        int seen = x.weight(0, i);
        int needed = x.weight(i + 1, 9);
        for (int m = 0; x.q + energy(m) <= cap; ++m) {
            for (int n = std::abs(m - a); n <= m + a; n += 2) {
                int q = x.q + energy(m) + energy(n);
                if (q + 3 * needed > cap)
                    break;
                for (int b = std::abs(m - n); b <= m + n; b += 2) {
                    if (q + 3 * (needed + (seen + b + 1) / 2) > cap)
                        break;
                    Cell y = x;
                    y.q = q;
                    y.n += m + n;
                    y.put(i, b);
                    add(out[y.code()], c);
                }
            }
        }
    }
    T.swap(out);
    std::cerr << "double " << i << " " << T.size() << "\n";
}

int main() {
    Dict current = layer();
    // Haar orthogonality makes the last contraction diagonal in the nine spins.
    struct Grade {
        int q, n;
        U count;
    };
    std::unordered_map<U, std::vector<Grade>> right;
    for (auto [key, c] : current) {
        Cell x(key);
        right[x.word].push_back({x.q, x.n, c});
    }
    for (int i = 0; i < 9; ++i)
        vertical(current, i);
    std::map<std::pair<int, int>, U> volume;
    for (auto [key, c] : current) {
        Cell x(key);
        auto hit = right.find(x.word);
        if (hit == right.end())
            continue;
        for (auto h : hit->second)
            if (x.q + h.q <= cap)
                add(volume[{x.n + h.n, x.q + h.q}], c, h.count);
    }
    for (auto [g, c] : volume)
        std::cout << g.second << " " << g.first << " " << c << "\n";
}
