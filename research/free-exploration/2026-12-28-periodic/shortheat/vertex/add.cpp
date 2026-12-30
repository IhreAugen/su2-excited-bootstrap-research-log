// Accumulate a dense matrix per vertex cluster for the proposal iteration.
#include <cstdint>
extern "C" void fill(int d, int ng, int const *ptr, int const *src,
                     int const *dst, int const *codes, double const *value,
                     double const *mat, double const *x, double const *y,
                     double *out) {
  int l = d * d;
  for (int i = 0; i < ng; i++) {
    double *O = out + int64_t(i) * l;
    double a = x[src[i]], b = y[src[i]];
    for (int k = ptr[i]; k < ptr[i + 1]; k++) {
      auto P = mat + int64_t(codes[k]) * l;
      double z = value[k] * (a * x[dst[k]] - b * y[dst[k]]);
      for (int u = 0; u < l; u++)
        O[u] += z * P[u];
    }
  }
}
