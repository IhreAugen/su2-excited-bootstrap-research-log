"""FLINT verification via ordinary generating-function powers.
Form the residual norm by differentiating kinetic generating polynomials
at 1 twice. No per-layer residual is imported.
"""

from collections import defaultdict
import json
from flint import fmpq as R, fmpq_mat as Mat, fmpq_poly as Poly
from signs import HERE, need

K = 7


def calc(j, L, B, v, u):
    logs = defaultdict(Poly)
    for row in (HERE / f"m{j}.txt").read_text().splitlines():
        a, b, q, c = row.split()
        a, b, q = int(a), int(b), int(q)
        need(0 < a <= b <= K and logs[a, b][q] == 0)
        logs[a, b][q] = R(c)
        logs[b, a][q] = R(c)
    p = [R(0)] * (2 * K + 2)
    for n in range(2, 2 * K + 1):
        options = {
            logs[i, n - i].derivative()(1) / 4
            for i in range(1, K + 1)
            if 1 <= n - i <= K
        }
        need(len(options) == 1)
        p[n] = options.pop()
    need(p[2] == 2 and not any(p[1::2]))
    full = defaultdict(Poly)
    full[0, 0] = Poly([1])
    previous = dict(full)
    for r in range(1, K + 1):
        work = defaultdict(Poly)
        for (a, b), f in previous.items():
            for (i, k), h in logs.items():
                if h and a + i <= K and b + k <= K:
                    work[a + i, b + k] += f * h / r
        for t, vv in work.items():
            full[t] += vv
        previous = work
    idx = range(K + 1)

    def M(fn):
        return Mat([[fn(i, k) for k in idx] for i in idx])

    p0 = M(lambda i, k: full[i, k](1))
    p1 = M(lambda i, k: full[i, k].derivative()(1) / 4)
    p2 = M(lambda i, k: (full[i, k].derivative().derivative()(1) + 4 * p1[i, k]) / 16)

    # Recursion applied on the right through column K-1. The remaining
    # corner <psi_K,W psi_K> vanishes by centre parity.
    def W(i, k):
        if k == K:
            return W(k, i) if i < K else R(0)
        return p1[i, k + 1] + sum(p[l] * p0[i, k + 1 - l] for l in range(2, k + 2))

    w = M(W)
    for a in p0, p1, p2, w:
        need(a == a.transpose())
    need(p0[0, 0] == 1 and all(p0[i, 0] == 0 for i in idx if i))
    lo = R(L, 10**6)
    b = R(B, 10**6)
    C = Mat([v])
    U = Mat([u + [0]])
    g = p1 - w
    trial = (C * (-g - lo * p0) * C.transpose())[0, 0]
    need(trial > 0 and u[0] != 0)
    room = (U * (g + b * p0) * U.transpose())[0, 0]
    # (G+b) sum a_i psi_i = h sum d_i psi_i + sum l_i psi_i.
    d = U - Mat([[0] + u])
    l = b * U - Mat([[sum(u[i] * p[i + 1 - k] for i in range(k + 1, K)) for k in idx]])
    residual = (
        d * p2 * d.transpose() + 2 * d * p1 * l.transpose() + l * p0 * l.transpose()
    )[0, 0]
    need(l[0, 0] == ((U * (g + b * p0))[0, 0]))
    cost = residual - l[0, 0] ** 2
    need(cost >= 0)
    gap = b - R(95277, 100000)
    need(gap > 0 and room * gap > cost, "block", j)

    def base(t):
        return int(t.p) // (int(t.q) * 10**6)

    print(
        "differentiated class",
        j,
        "trial floor",
        base(trial),
        "net floor",
        base(room - cost / gap),
    )


if __name__ == "__main__":
    for j, trial in enumerate(json.loads((HERE / "trials.json").read_text()), 1):
        calc(j, *trial)
