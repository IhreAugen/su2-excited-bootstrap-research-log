// The 3-period cube. Adapted from ../slab/shapes.cpp for 81 faces and 29 cycles.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
using Mask = __uint128_t;
using Site = std::array<int, 3>;
using Shape = std::vector<int>;
using Action = std::array<int, 81>;
constexpr Site box{3, 3, 3};
constexpr Mask bit(int x) { return Mask{1} << x; }
void check(bool b, const char *msg) {
    if (!b)
        throw std::runtime_error(msg);
}
int weight(Mask v) { return __builtin_popcountll(v) + __builtin_popcountll(v >> 64); }
int lowest(Mask v) {
    auto low = static_cast<unsigned long long>(v);
    return low ? __builtin_ctzll(low) : 64 + __builtin_ctzll(v >> 64);
}
Site start(int f) { return {f / 27, (f / 9) % 3, (f / 3) % 3}; }
int label(Site x, int normal) {
    int t = 0;
    for (int i = 0; i < 3; ++i)
        t = t * box[i] + (x[i] % box[i] + box[i]) % box[i];
    return 3 * t + normal;
}
Site step(Site x, int i) {
    ++x[i];
    return x;
}

struct Graph {
    std::array<Mask, 81> boundary{}, touch{};
    std::array<std::vector<Action>, 81> fix{};
    Graph() {
        for (int f = 0; f < 81; ++f) {
            auto x = start(f);
            int a = (f + 1) % 3, b = (f + 2) % 3;
            boundary[f] = bit(label(x, a)) | bit(label(step(x, a), b)) | bit(label(step(x, b), a)) |
                          bit(label(x, b));
            check(weight(boundary[f]) == 4, "face");
        }
        for (int i = 0; i < 81; ++i)
            for (int j = 0; j < 81; ++j)
                if (boundary[i] & boundary[j])
                    touch[i] |= bit(j);

        for (auto pi :
             {Site{0, 1, 2}, Site{0, 2, 1}, Site{1, 0, 2}, Site{1, 2, 0}, Site{2, 0, 1}, Site{2, 1, 0}})
            for (int signs = 0; signs < 8; ++signs)
                for (int v = 0; v < 27; ++v) {
                    auto shift = start(3 * v);
                    Action a{};
                    for (int f = 0; f < 81; ++f) {
                        auto x = start(f);
                        Site y{};
                        for (int d = 0; d < 3; ++d) {
                            // Reflect the anchored interval, then translate.
                            y[pi[d]] = shift[pi[d]] + ((signs >> d) & 1 ? -x[d] - (d != f % 3) : x[d]);
                        }
                        a[f] = label(y, pi[f % 3]);
                    }
                    for (int f = 0; f < 81; ++f)
                        if (a[f] == 0)
                            fix[f].push_back(a);
                }
        for (int f = 0; f < 81; ++f)
            check(fix[f].size() == 16, "anchor");
    }

    // Translation and coordinate permutations take any most frequent face to zero.
    std::pair<Shape, int> orbit(const Shape &s) const {
        std::array<int, 81> count{};
        int top = 0;
        for (int f : s)
            top = std::max(top, ++count[f]);
        Shape best, w(s.size());
        int stab = 0;
        for (int f : s) {
            if (count[f] != top)
                continue;
            count[f] = 0;
            for (const auto &a : fix[f]) {
                for (size_t i = 0; i < s.size(); ++i)
                    w[i] = a[s[i]];
                std::sort(w.begin(), w.end());
                if (!stab || w < best) {
                    best = w;
                    stab = 1;
                } else if (w == best)
                    ++stab;
            }
        }
        check(stab > 0 && 1296 % stab == 0, "stabilizer");
        return {best, stab};
    }

    std::vector<Mask> kernel() const {
        std::array<Mask, 81> cols{}, change{};
        std::vector<Mask> odd;
        for (int i = 0; i < 81; ++i) {
            Mask x = boundary[i], z = bit(i);
            while (x) {
                int j = lowest(x);
                if (!cols[j]) {
                    cols[j] = x;
                    change[j] = z;
                    break;
                }
                x ^= cols[j];
                z ^= change[j];
            }
            if (!x)
                odd.push_back(z);
        }
        check(odd.size() == 29, "nullity");
        return odd;
    }
    bool connected(const Shape &s) const {
        Mask set = 0, reach = bit(s[0]);
        for (int f : s)
            set |= bit(f);
        for (;;) {
            Mask old = reach;
            for (int f : s)
                if (reach & bit(f))
                    reach |= (set & touch[f]);
            if (old == reach)
                return reach == set;
        }
    }
    void run(int cutoff) const {
        auto base = kernel();
        std::vector<std::map<Shape, int>> rows(cutoff + 1);
        rows[2].insert(orbit({0, 0}));
        Mask v = 0;
        for (int i = 1; i < (1 << 29); ++i) {
            v ^= base[__builtin_ctz(i)];
            int n = weight(v);
            if (n > cutoff)
                continue;
            Shape s;
            for (Mask u = v; u; u &= u - 1)
                s.push_back(lowest(u));
            rows[n].insert(orbit(s));
        }
        for (int n = 2; n <= cutoff; ++n) {
            long long connected_orbits = 0, embeddings = 0;
            for (const auto &[s, st] : rows[n]) {
                if (connected(s)) {
                    ++connected_orbits;
                    embeddings += 1296 / st;
                    std::cout << n << ' ' << st;
                    for (int f : s)
                        std::cout << ' ' << f;
                    std::cout << '\n';
                }
                if (n + 2 > cutoff)
                    continue;
                Mask neighborhood = 0;
                for (int f : s)
                    neighborhood |= touch[f];
                Shape t = s;
                for (; neighborhood; neighborhood &= neighborhood - 1) {
                    int f = lowest(neighborhood);
                    t.resize(n);
                    t.push_back(f);
                    t.push_back(f);
                    rows[n + 2].insert(orbit(t));
                }
            }
            if (!rows[n].empty())
                std::cerr << "degree " << n << " total orbits " << rows[n].size() << " connected "
                          << connected_orbits << " embeddings " << embeddings << '\n';
            rows[n].clear();
            std::cout.flush();
        }
        check(bool(std::cout), "write");
    }
};
} // namespace
int main(int argc, char **argv) {
    int n = argc == 2 ? std::stoi(argv[1]) : 17;
    check(n >= 2 && n <= 17, "order");
    Graph{}.run(n);
}
