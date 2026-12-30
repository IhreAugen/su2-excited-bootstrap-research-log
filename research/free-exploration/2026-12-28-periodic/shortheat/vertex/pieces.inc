void corners(int id, int j, Int t, const Occupation &n, const Face &f,
             const std::array<int, 4> &s) {
  std::vector<Int> records;
  for (int a = 0; a < 4; ++a) {
    int b = (a + 3) % 4, x = f.sites[a], u = f.path[a], v = f.path[b];
    if (!n[u] || !n[v])
      continue;
    std::vector<std::pair<int, int>> legs;
    for (auto [e, _] : g.incidence[x])
      if (n[e])
        legs.emplace_back(n[e], e);
    if (legs.size() < 4)
      continue;
    std::sort(legs.begin(), legs.end());
    int word = 0, i = -1, k = -1;
    for (int l = 0; l < int(legs.size()); l++) {
      auto [d, e] = legs[l];
      require(0 < d && d < 10, "digit");
      word = 10 * word + d;
      if (e == u)
        i = l;
      if (e == v)
        k = l;
    }
    int p = s[a], r = s[b];
    if (i > k) {
      std::swap(i, k);
      std::swap(p, r);
    }
    require(0 <= i && i < k && k < 6, "pair");
    Int key =
        (((Int(word) * 6 + i) * 6 + k) * 4 + 2 * (p > 0) + (r > 0)) * 18 + x;
    records.push_back(key);
  }
  if (!records.empty()) {
    std::cout << id << " " << j << " " << t;
    for (auto code : records)
      std::cout << " " << code;
    std::cout << "\n";
  }
}
