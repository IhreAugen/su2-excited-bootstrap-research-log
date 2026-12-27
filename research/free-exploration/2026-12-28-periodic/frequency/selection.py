"""Optional numerical history of the fixed trial polynomial. No coefficient data or gap bounds are inputs."""

import numpy as np
from numpy.polynomial.legendre import leggauss

# For the Gram dual use eight Gauss nodes per panel of length 1/8 up to 15.
u, w = leggauss(8)
x = ((u[None, :] + 1) / 2 + np.arange(120)[:, None]).ravel() / 8
w = np.tile(w / 16, 120)
p = np.sqrt(w * (9 / 16 * np.exp(-1.5 * x) + 3 / 16 * np.exp(-3.5 * x)) / 6)
d = np.abs(x[:, None] - x[None, :])
H = p[:, None] * p[None, :] * np.exp(-1.5 * d)
nodes = np.array([0.0, 1.0, 2.5, 3.5])
vals = []
for a in nodes:
    z = a * d / 2
    M = H * (np.cos(z) + 1.5 * d * np.sinc(z / np.pi))
    s = np.linalg.eigvalsh(M)[-4:][::-1]
    vals.append([float(f"{q:.8f}") for q in s[1:]])
    print(a, *[f"{q:.8f}" for q in s])
z = nodes**2
for row in np.array(vals).T:
    y = row * 10**6
    mat = np.column_stack([np.ones_like(z), z, z * z, -y * z])
    coefficients = np.linalg.solve(mat, y)
    print("trial shift", *[int(round(v * 10**5)) for v in coefficients])
