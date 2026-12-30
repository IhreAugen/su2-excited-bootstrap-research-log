int main(int argc, char **argv) try {
  require(argc == 2, "supply sector");
  std::ios::sync_with_stdio(false);
  std::cin.tie(nullptr);
  Torus g;
  Graph bound(g);
  int sector = std::stoi(argv[1]), n, count, edges;
  Int unit;
  std::cin >> n >> count >> edges >> unit;
  require(std::cin && unit == scale && 370 < n && n < count, "header");
  bound.low = n;
  bound.number.reserve(count);
  for (int i = 0; i < count; ++i) {
    int idx, mult, charge, q, k;
    std::cin >> idx >> mult >> charge >> q >> k;
    require(std::cin && i == idx && k >= 2 && k <= 18, "header");
    Word w;
    for (int a = 0; a < k; ++a) {
      int e;
      std::cin >> e;
      require(std::cin && 0 <= e && e < 54, "edge");
      w += char(e);
    }
    require((charge == sector || i < 370) && g.charge(w) == charge &&
                bound.add(w, mult) == i,
            "inventory");
  }
  for (int i = 0; i < n; ++i)
    if (g.charge(bound.states[i]) == sector) {
      bound.row(i);
      require(int(bound.states.size()) == count, "missing target");
    }
  require(bool(std::cout), "polar tape");
  return 0;
} catch (const std::exception &e) {
  std::cerr << e.what() << "\n";
  return 2;
}
