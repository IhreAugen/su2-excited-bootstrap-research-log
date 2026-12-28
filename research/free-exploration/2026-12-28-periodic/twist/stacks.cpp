// Appended to the code before main() in ../eighth/encode.cpp.
// Use a stack displaced in both directions. Keep all words, including charge zero.
int main() {
    std::map<Word, std::array<long long, 3>> totals;
    int n, stab, old = 0;
    auto flush = [&]() {
        for (auto &[word, value] : totals) {
            std::cout << old;
            for (auto x : value)
                std::cout << " " << x;
            for (auto x : word)
                std::cout << " " << x;
            std::cout << "\n";
        }
        totals.clear();
    };
    while (std::cin >> n) {
        require(n >= old && n >= 2 && n <= 15 && bool(std::cin >> stab) && stab > 0 && 288 % stab == 0,
                "header");
        if (n != old) {
            flush();
            old = n;
        }
        std::map<int, int> mass;
        unsigned bin = 0;
        for (int i = 0; i < n; ++i) {
            int f;
            require(bool(std::cin >> f) && 0 <= f && f < 54, "representative");
            ++mass[f];
            if (f / 27 == 1 && f % 3 == 1 && f / 3 % 3 == 2)
                bin ^= 1;
            if (f / 27 == 1 && f % 3 == 2 && f / 9 % 3 == 2)
                bin ^= 2;
        }
        Code c;
        for (auto [f, m] : mass)
            c.add(f, 2, m);
        totals[c.canonical()][__builtin_popcount(bin)] += 288 / stab;
    }
    flush();
    require(std::cin.eof() && bool(std::cout), "io");
}
