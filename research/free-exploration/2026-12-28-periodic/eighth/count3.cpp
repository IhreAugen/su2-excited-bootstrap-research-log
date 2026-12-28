// Check all degrees 2..17 on the cubic three-torus. This uses doubled centres to
// audit the orbits and cube boundaries plus three planes to count raw embeddings.
// Adapted from ../odd3/census.cpp with a distinct count for the empty odd seed.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>

namespace {
using Bits = __uint128_t;
using V = std::array<int, 3>;
using Block = std::array<int, 81>;
using Totals = std::array<long long, 18>;
using Word = std::vector<int>;
constexpr int cap = 17;
void check(bool ok, const char *reason) {
    if (!ok)
        throw std::runtime_error(reason);
}
Bits bit(int i) { return Bits(1) << i; }
int count(Bits v) { return __builtin_popcountll(v) + __builtin_popcountll(v >> 64); }
int first(Bits v) {
    unsigned long long u = v;
    return u ? __builtin_ctzll(u) : 64 + __builtin_ctzll(v >> 64);
}
V coords(int j) { return {j / 9, (j / 3) % 3, j % 3}; }
int label(V v, int a) { return (((v[0] % 3) * 3 + v[1] % 3) * 3 + v[2] % 3) * 3 + a; }

struct Cube {
    std::array<Bits, 81> edges{}, touch{};
    std::array<Bits, 26> cells{};
    std::array<Bits, 3> planes{};
    std::vector<Block> group;
    Totals totals{}, seeds{};

    Cube() {
        for (int j = 0; j < 27; ++j)
            for (int a = 0; a < 3; ++a) {
                V x = coords(j), y = x;
                int p = label(x, a);
                for (int b = 0; b < 3; ++b)
                    if (b != a) {
                        V z = x;
                        ++z[3 - a - b];
                        edges[p] |= bit(label(x, b)) | bit(label(z, b));
                    }
                if (!x[a])
                    planes[a] ^= bit(p);
                ++y[a];
                if (j > 0)
                    cells[j - 1] ^= bit(p) ^ bit(label(y, a));
            }
        for (int p = 0; p < 81; ++p)
            for (int q = 0; q < 81; ++q)
                if (edges[p] & edges[q])
                    touch[p] |= bit(q);
        for (Bits s : cells)
            check(!boundary(s) && count(s) == 6, "cube");
        for (Bits s : planes)
            check(!boundary(s) && count(s) == 9, "plane");
        V perm{0, 1, 2};
        do {
            for (int mask = 0; mask < 8; ++mask)
                for (int site = 0; site < 27; ++site) {
                    V v = coords(site);
                    Block image{};
                    for (int p = 0; p < 81; ++p) {
                        V x = coords(p / 3), z{};
                        int normal = -1;
                        for (int j = 0; j < 3; ++j) {
                            int k = perm[j];
                            int u = 2 * x[k] + (k != p % 3);
                            int s = 6 + 2 * v[j] + ((mask >> j & 1) ? -u : u);
                            if (!(s & 1))
                                normal = j;
                            z[j] = s / 2;
                        }
                        check(normal >= 0, "normal");
                        image[p] = label(z, normal);
                    }
                    check(std::set<int>(image.begin(), image.end()).size() == 81, "permutation");
                    group.push_back(image);
                }
        } while (std::next_permutation(perm.begin(), perm.end()));
        check(std::set<Block>(group.begin(), group.end()).size() == 1296, "group order");
    }
    Bits boundary(Bits p) const {
        Bits a = 0;
        for (; p; p &= p - 1)
            a ^= edges[first(p)];
        return a;
    }
    bool connected(Bits p) const {
        check(p != 0, "empty");
        Bits q = bit(first(p));
        while (q) {
            int i = first(q);
            p &= ~bit(i);
            q = (q | touch[i]) & p;
        }
        return !p;
    }
    void extend(Bits s, int lo, int k, int size) {
        if (connected(s)) {
            // 'size' available locations for the remaining indistinguishable pairs.
            long long choices = 1;
            for (int d = 0; k + 2 * d <= cap; ++d) {
                totals[k + 2 * d] += choices;
                choices = choices * (size + d) / (d + 1);
            }
        }
        if (k + 2 > cap)
            return;
        for (int p = lo; p < 81; ++p)
            if (!(s & bit(p)))
                extend(s | bit(p), p + 1, k + 2, size + 1);
    }
    // Root a connected DISTINCT face set at face 0. Branch on the first
    // neighbouring face still available. Earlier choices stay forbidden.
    std::array<long long, 9> rooted{};
    void around(Bits blocked, Bits frontier, int n) {
        ++rooted[n];
        if (n == 8)
            return;
        if (n == 7) {
            rooted[8] += count(frontier);
            return;
        }
        while (frontier) {
            int f = first(frontier);
            frontier &= frontier - 1;
            blocked |= bit(f);
            around(blocked, frontier | (touch[f] & ~blocked), n + 1);
        }
    }
    void empty_seed() {
        around(bit(0), touch[0] & ~bit(0), 1);
        for (int n = 1; n <= 8; ++n) {
            // Each unrooted set has n choices of root, all 81 faces equivalent.
            check((rooted[n] * 81) % n == 0, "root count");
            long long weight = (rooted[n] * 81) / n;
            long long decorate = 1;
            for (int d = 0; 2 * (n + d) <= cap; ++d) {
                totals[2 * (n + d)] += weight * decorate;
                decorate = decorate * (n + d) / (d + 1);
            }
            std::cerr << "empty seed size " << n << " rooted " << rooted[n] << " sets " << weight
                      << '\n';
        }
    }
    void scan() {
        empty_seed();
        for (int mask = 0; mask < 8; ++mask) {
            Bits s = 0;
            for (int i = 0; i < 3; ++i)
                if (mask >> i & 1)
                    s ^= planes[i];
            for (unsigned j = 0; j < (1u << 26); ++j) {
                if (j)
                    s ^= cells[__builtin_ctz(j)];
                int n = count(s);
                if (n > cap || !n)
                    continue;
                check((n & 1) == (count(mask) & 1) && !boundary(s), "cycle");
                ++seeds[n];
                extend(s, 0, n, n);
            }
        }
    }
    void audit(std::istream &in) const {
        Totals actual{}, orbits{};
        std::set<Word> seen;
        int n, t;
        while (in >> n) {
            check(bool(in >> t) && t > 0 && 1296 % t == 0 && n > 0 && n <= cap, "header");
            Word x(n), tmp(n), best;
            Bits s = 0, odd = 0;
            for (int &q : x) {
                check(bool(in >> q) && q >= 0 && q < 81, "site");
                s |= bit(q);
                odd ^= bit(q);
            }
            check(std::is_sorted(x.begin(), x.end()) && connected(s) && !boundary(odd), "support");
            int fixed = 0;
            for (auto &p : group) {
                for (int i = 0; i < n; ++i)
                    tmp[i] = p[x[i]];
                std::sort(tmp.begin(), tmp.end());
                if (tmp == x)
                    ++fixed;
                if (best.empty() || tmp < best)
                    best = tmp;
            }
            check(seen.insert(best).second && fixed == t, "orbit");
            ++orbits[n];
            actual[n] += 1296 / t;
        }
        check(in.eof() && actual == totals, "missing");
        for (int j = 2; j <= cap; ++j)
            if (totals[j])
                std::cout << j << " odd supports " << seeds[j] << " connected orbits " << orbits[j]
                          << " embeddings " << totals[j] << '\n';
    }
};
} // namespace

int main(int argc, char **argv) {
    check(argc == 2, "census reps");
    std::ifstream file(argv[1]);
    check(bool(file), "input");
    Cube cube;
    cube.scan();
    std::cerr << "raw counts complete\n";
    cube.audit(file);
}
