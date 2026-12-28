// Project the product of endpoint characters to a singlet at each completed vertex.
// The output is a table of dimensions, not a heat trace at nonzero coupling.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>
#include <string>

using Key = std::uint64_t;
using Count = std::uint64_t;
using Table = std::unordered_map<Key, Count>;

static void need(bool x, const char *what) {
    if (!x)
        throw std::runtime_error(what);
}
constexpr int vertices = 18;
constexpr int edges = 54;
constexpr int step[3] = {9, 3, 1}, side[3] = {2, 3, 3};
constexpr int base = 16;
constexpr int slots = (64 - base) / 4;

int main(int argc, char **argv) {
    need(argc == 3, "limit and order required");
    const int cutoff = std::stoi(argv[1]);
    need(cutoff >= 6 && cutoff <= 90, "cutoff must lie in [6,90]");
    const int method = std::stoi(argv[2]);
    need(method == 0 || method == 1, "order");
    std::array<int, vertices> seq = {17, 16, 14, 13, 15, 11, 8, 10, 7, 12, 5, 4, 9, 6, 3, 2, 1, 0};
    if (method == 1)
        std::iota(seq.begin(), seq.end(), 0);
    std::vector<std::pair<int, int>> list;
    std::array<bool, vertices> prior{};
    for (int x : seq) {
        need(!prior.at(x), "order");
        for (int j = 0; j < 3; ++j)
            for (int sign : {1, -1}) {
                int a = x / step[j] % side[j];
                int y = x + step[j] * ((a + sign + side[j]) % side[j] - a);
                if (!prior.at(y))
                    list.emplace_back(x, y);
            }
        prior[x] = true;
    }
    need(list.size() == edges, "graph");
    std::array<int, vertices> position, remaining;
    position.fill(-1);
    remaining.fill(6);
    std::array<bool, slots> used{};
    auto shift = [&](int t) {
        if (position[t] < 0) {
            int i = 0;
            while (i < slots && used[i])
                ++i;
            need(i < slots, "width");
            used[i] = true;
            position[t] = i;
        }
        return base + 4 * position[t];
    };
    auto close = [&](int t) {
        if (remaining[t] == 0) {
            used.at(position[t]) = false;
            position[t] = -1;
        }
    };
    // Bits 0..6 and 7..11 store q and j. Bits 12..15 store sum(boundary spins)/2.
    Table now, after;
    now.emplace(0, 1);
    int k = 0;
    for (auto [x, y] : list) {
        int sx = shift(x), sy = shift(y);
        need(sx != sy && remaining[x] > 0 && remaining[y] > 0, "edge");
        bool finalX = --remaining[x] == 0, finalY = --remaining[y] == 0;
        after.clear();
        const Key keep = ~((Key(15) << sx) | (Key(15) << sy) | Key(65535));
        for (const auto &row : now) {
            Key code = row.first;
            int q = code & 127, j = (code >> 7) & 31, b = (code >> 12) & 15;
            int u = (code >> sx) & 15, v = (code >> sy) & 15;
            int first = finalX ? u : (finalY ? v : 0);
            if (finalX && finalY && u != v)
                continue;
            for (int n = first;; ++n) {
                int e = q + n * (n + 2), s = j + n;
                if (e > cutoff || ((finalX || finalY) && n != first))
                    break;
                for (int a = std::abs(u - n); a <= (finalX ? 0 : u + n); a += 2) {
                    for (int c = std::abs(v - n); c <= (finalY ? 0 : v + n); c += 2) {
                        int load = b + (a + c - u - v) / 2;
                        // A future strand reduces the sum of outstanding spins by at most two.
                        // One fixed vertex receives at most one endpoint of it.
                        if (e + 3 * std::max({a, c, load}) > cutoff)
                            break;
                        need(load <= 15 && a <= 15 && c <= 15 && s < 32 && load >= 0, "packing");
                        Key z = (code & keep) | (Key(a) << sx) | (Key(c) << sy) |
                                Key(e | (s << 7) | (load << 12));
                        Count &dest = after[z];
                        need(dest <= UINT64_MAX - row.second, "integer overflow");
                        dest += row.second;
                    }
                }
            }
        }
        close(x);
        close(y);
        now.swap(after);
        std::cerr << ++k << " " << now.size() << "\n";
    }
    for (int n : remaining)
        need(n == 0, "vertex degree");
    std::vector<std::pair<Key, Count>> result(now.begin(), now.end());
    std::sort(result.begin(), result.end());
    for (auto [code, num] : result) {
        need((code >> 12) == 0, "unfinished");
        std::cout << (code & 127) << " " << (code >> 7) << " " << num << "\n";
    }
}
