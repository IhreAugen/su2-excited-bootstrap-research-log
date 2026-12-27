#include <algorithm>
#include <cstdio>
#include <cstdlib>

#include <array>
#include <cmath>
#include <random>
using namespace std;
constexpr int M = 256;
using route = array<int, M>;
// Any b>1, q=e^(-residual energy) ∈[0,1]. Return at upper b.
// Heuristic for proposing integer sides only. All proposals are checked in
// check.py, which never uses this function or any of its score estimates.
double cost(double S, double b, double a) {
    if (S <= 1e-15)
        return 0;
    if (S > .69314718 * (b - 1))
        return 1e20;
    double q = min(expm1(S / b), 0.99), r = 0;
    for (int i = 0; i < 9; i++) {
        r = pow(q, b);
        double df = b * (q - r) / (q * (1 + r) * (1 + q));
        if (!(df > 0))
            return 1e20;
        double err = S - b * log1p(q) + log1p(r);
        if (fabs(err) < 1e-16 + 1e-11 * S)
            break;
        q += err / df;
    }
    if (!(q > 0 && q < 1.))
        return 1e20;
    // Optional conservative penalty used in the first search.
    if ((a * b - 1) * pow(r, a - 1) * (1 + r) > (b - 1))
        return a * log1p(r);
    return a * log1p(r) - log1p(pow(r, a));
}
int base = 6;
double run(const route &A, int N, double S, bool show = false) {
    int x[4] = {2 * base, 2 * base, 2 * base, 2 * base};
    double d[M], a[M];
    for (int n = 0; n < N; n++) {
        int k = n % 4;
        int to = n >= N - 12 ? x[k] * 2 : A[n];
        if (to <= x[k])
            return 1e20;
        double g = a[n] = 1. * to / x[k], w = 1., b = 0, dmin = 1e20, rsel = 0;
        int jsel = 0;
        for (int j = n; j >= 0 && j >= n - 27; j--) {
            // At j there was pre-update x[k]. For n-j>=4 etc.
            if ((n - j) % 4 == 0 && j < n) {
                double h = cost(b, x[k] * 1. / (j < 4 ? 2 * base : A[j - 4]), g);
                if (h < dmin) {
                    dmin = h;
                    jsel = j;
                    rsel = b;
                }
            }
            if (j == 0) {
                b += w * S;
                double h = cost(b, x[k] * 1. / base, g);
                if (h < dmin) {
                    dmin = h;
                    jsel = -1;
                    rsel = b;
                }
            } else {
                b += w * d[j - 1];
                w *= a[j - 1];
            }
        }
        d[n] = dmin;
        if (show)
            printf("%d %d %d %.4g %d %.5g\n", n, x[k], to, dmin, jsel, rsel);
        if (dmin > 1)
            return 1e20;
        x[k] = to;
    }
    double c = 0;
    for (int i = N - 4; i < N; i++)
        c = c * a[i] + d[i];
    return c;
}
double score(const route &A, int N, double lo, double hi) {
    if (run(A, N, lo) > .021)
        return lo;
    for (int i = 0; i < 14; i++) {
        double s = (lo + hi) / 2;
        if (run(A, N, s) < .021)
            lo = s;
        else
            hi = s;
    }
    return lo;
}
void print(const route &A, int N, double s) {
    printf("%.10f ", s);
    for (int i = 0; i < N - 12; i++)
        printf("%d ", A[i]);
    printf("\n");
    fflush(stdout);
}
// Recreate the trial with ./probe 18 6100. The first 13 rows of four
// integers and the following time are used for the irregular path.
int main(int argc, char **argv) {
    if (argc != 3)
        return 2;
    int n = atoi(argv[1]);
    if (n < 4 || n > 20 || atoi(argv[2]) > 20000)
        return 2;
    int N = n * 4 + 12;
    mt19937 rng(17);
    route A = {};
    for (int j = 0; j < n; j++)
        for (int k = 0; k < 4; k++)
            A[4 * j + k] = round(2 * base * pow(1.3, j + 1.));

    for (int i = N - 12; i < N; i++)
        A[i] = 2 * A[i - 4];

    double S = score(A, N, .01, .08);
    auto best = A;
    double rec = S;
    print(A, N, S);
    for (int m = 0; m < atoi(argv[2]); m++) {
        route trial = A;
        int pos = rng() % (N - 12);
        if (rng() % 4 == 0)
            pos %= 10;
        int step = rng() % 4;
        double r = (rng() % 2 ? .05 : -.05) * (rng() % 18 + 2) / 10;
        int lim = step >= 2 ? min(int(rng() % 20) + 2, N - 12 - pos) : 1;
        if (step == 3)
            pos = pos / 4 * 4;
        for (int i = pos; i < min(N - 12, pos + lim); i++) {
            if (step == 2 && (i - pos) % 4)
                continue;
            trial[i] += int(r * trial[i] + copysign(1., r));
            if (trial[i] > 10000000)
                trial[i] = A[i];
            if (trial[i] <= (i < 4 ? 2 * base : trial[i - 4]))
                trial[i] = (i < 4 ? 2 * base : trial[i - 4]) + 1;
        }
        for (int i = N - 12; i < N; i++)
            trial[i] = 2 * trial[i - 4];
        double range = m % 450 < 30 ? 2e-6 : 1e-9;
        double t = score(trial, N, S - range, S + .0007);
        if (t > S - range + 1e-8) {
            A = trial;
            S = t;
        }
        if (S > rec) {
            best = A;
            rec = S;
            if (m % 9 == 0)
                print(A, N, rec);
        }
        if (m % 450 == 449) {
            A = best;
            S = rec;
        }
    }
    print(best, N, rec);
}
