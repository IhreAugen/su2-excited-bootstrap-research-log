// Signed trace grouping. Same lexicographic rule as bulk/orbits.py,
// with prefix pruning and a link-indexed search for the next face.
#include <algorithm>
#include <array>
#include <cstdlib>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>

namespace {
using Cell = std::array<int, 4>;
using Key = std::array<int, 5>;
using Order = std::array<Key, 17>;
using Word = std::vector<int>;
using Point = std::array<int, 3>;
void require(bool ok, const char *msg) {
    if (!ok)
        throw std::runtime_error(msg);
}
Cell face(int f, int l) {
    Point x{f / 27, (f / 9) % 3, (f / 3) % 3};
    auto link = [l](Point y, int i) { return 1 + i + 3 * ((y[0] % l * 3 + y[1] % 3) * 3 + y[2] % 3); };
    const int a = (f % 3 == 0), b = (f % 3 == 2 ? 1 : 2);
    Point y = x, z = x;
    ++y[a];
    ++z[b];
    return {link(x, a), link(y, b), -link(z, a), -link(x, b)};
}
struct Mapping {
    std::array<int, 82> forward{}, raw{};
    int n = 0;
    int encode(int e) {
        int &j = forward[std::abs(e)];
        const int sign = e < 0 ? -1 : 1;
        if (!j) {
            j = sign * (++n);
            raw[n] = e;
        }
        return sign * j;
    }
};
struct Code {
    std::array<Cell, 17> cells{};
    std::array<unsigned, 82> through{};
    std::array<int, 17> mass{};
    Order best{}, trial{};
    int count = 0;
    bool known = false;
    void add(int id, int l, int weight) {
        require(id >= 0 && id < 27 * l && count < 17, "face");
        cells[count] = face(id, l);
        for (int e : cells[count])
            through[std::abs(e)] |= 1u << count;
        mass[count++] = weight;
    }
    // The chosen common link must be first and positively oriented in the code.
    void place(int i, int e, int pos, unsigned mask, Mapping state) {
        int index = 0;
        auto &w = cells[i];
        while (index < 4 && std::abs(w[index]) != std::abs(e))
            ++index;
        require(index < 4, "link");
        int s = w[index] == e ? 1 : -1;
        auto &row = trial[pos];
        row[0] = -mass[i];
        for (int a = 0; a < 4; ++a)
            row[a + 1] = state.encode(s * w[(4 + index + s * a) % 4]);
        if (known && std::lexicographical_compare(best.begin(), best.begin() + pos + 1, trial.begin(),
                                                  trial.begin() + pos + 1))
            return;
        mask &= ~(1u << i);
        if (!mask) {
            require(pos + 1 == count, "word");
            best = trial;
            known = true;
            return;
        }
        for (int j = 1; j <= state.n; ++j) {
            const int raw = state.raw[j];
            unsigned pending = through[std::abs(raw)] & mask;
            if (!pending)
                continue;
            for (; pending; pending &= pending - 1)
                place(__builtin_ctz(pending), raw, pos + 1, mask, state);
            return;
        }
        throw std::runtime_error("disconnected");
    }
    Word canonical() {
        int top = *std::max_element(mass.begin(), mass.begin() + count);
        for (int i = 0; i < count; ++i)
            if (mass[i] == top) {
                for (int e : cells[i])
                    for (int s : {1, -1})
                        place(i, s * e, 0, (1u << count) - 1, {});
            }
        require(known, "empty");
        Word word;
        std::array<int, 82> occupancy{};
        for (int i = 0; i < count; ++i) {
            const auto &row = best[i];
            for (int j = 0; j < -row[0]; ++j)
                for (int k = 1; k <= 4; ++k) {
                    ++occupancy[std::abs(row[k])];
                    word.push_back(row[k]);
                }
        }
        for (int a : occupancy)
            require(a % 2 == 0, "parity");
        return word;
    }
};
} // namespace
int main(int argc, char **argv) try {
    require(argc == 3, "encode short_length degree");
    int l = std::stoi(argv[1]), degree = std::stoi(argv[2]);
    require((l == 2 || l == 3) && 2 <= degree && degree <= 17, "parameters");
    int group = l == 2 ? 288 : 1296;
    std::map<Word, long long> totals;
    long long orbits = 0, embeddings = 0;
    int n, stab;
    while (std::cin >> n) {
        require(n == degree && bool(std::cin >> stab) && stab > 0 && group % stab == 0, "header");
        Code c;
        int last = -1, size = 0;
        for (int i = 0, f; i < n; ++i) {
            require(bool(std::cin >> f) && f >= 0 && f >= last, "representative");
            if (f != last) {
                if (size)
                    c.add(last, l, size);
                last = f;
                size = 0;
            }
            ++size;
        }
        c.add(last, l, size);
        totals[c.canonical()] += group / stab;
        embeddings += group / stab;
        ++orbits;
    }
    require(orbits > 0 && std::cin.eof(), "end");
    for (const auto &[word, m] : totals) {
        require(int(word.size()) == 4 * degree && m > 0, "multiplicity");
        std::cout << m;
        for (int a : word)
            std::cout << ' ' << a;
        std::cout << '\n';
    }
    require(bool(std::cout), "write");
    std::cerr << degree << " orbits " << orbits << " groups " << totals.size() << " embeddings "
              << embeddings << '\n';
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 2;
}
