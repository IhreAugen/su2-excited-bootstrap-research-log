# SU(2) momentum-resolved vacuum-moment prototype

Independent read-only research supplement. The original GitHub repository is not modified. All energies are in units of kappa, with G = sum C_e - r sum W_p, W=Tr(U)/2 and C_e=j(j+1).

## Reproduce

Python 3 with NumPy and SciPy:

```sh
python -m pip install numpy scipy
OPENBLAS_NUM_THREADS=1 python su2_momentum.py
python sdp_certificate.py
```

`results.txt` records the actual execution. `su2_momentum.py` checks the following:

* Periodic 3D lattice (L=6): 12 neighbors sharing an edge per plaquette; random SU(2) quaternion field finite differences for all 36 origin pairs and two multi-edge contractions with a six-edge rectangle. All free momentum blocks equal 3.
* Independent explicit real-space vs Fourier convolution check on L=3 using a synthetic Hermitian kernel (this is not a physical interacting vacuum).
* Finite-volume second-order degenerate perturbation coefficient for the three low bands, including the scalar coefficient -71/420. This is not an all-r bound.
* Open two-plaquette SU(2) graph, exact Haar reduction to x,y,z traces, floating polynomial Galerkin diagonalization in exchange-even and exchange-odd sectors at degrees 4 and 7; separate approximate moment Ritz values, enriched Ritz values and a fixed perturbatively corrected trial. These are not exact periodic momentum states. The floating relative eigenvalues are not certified upper/lower gaps.
* For the same open graph, exact rational polynomial integration and residual estimates certify the two plaquette-only and two fixed enriched quotient upper bounds at r=0,0.05,0.1,0.5,1. No electric representation truncation is assumed in these certificates. The trial polynomial is rounded to rationals and all certification arithmetic is independent of the Galerkin floating eigenvalue. The reported bounds are rounded upward to 9 decimal places.

## Connect an external vacuum SDP

`geometry(L)` returns `(displacements, orientations, adjacency, joins)`. Each joined word is a list of signed links `(basepoint, axis, sign)`. Canonicalize these words with the external loop machinery and assemble the moments. `plaquette_kernels(mean, raw, joined, adjacency)` accepts:

* `mean[i]` = vacuum mean of the origin plaquette, three orientations ordered xy,xz,yz;
* `raw[d,i,j]` = raw product moment of origin and displacement d;
* `joined[d,i,j]` = sum of joined loop means over the common edges of distinct loops (zero for diagonal and nonneighbors).

Use `fourier` on both real-space kernels and `ritz` for a numerical trial direction. A feasible floating vacuum point is not the physical ground state, so its Ritz value is not a certificate. At nonzero k the centering term cancels and fixed-direction numerator and denominator are affine in the moments. At k=0 use a certified interval on the mean and an affine secant upper bound on its square, or a conservative squared upper bound. Certify positive denominator and upper support of D-bS. For generic Fourier phases, use certified algebraic arithmetic or rational coefficient enclosures and add the error using moment box bounds. The exact rational verifier `sdp_certificate.py` checks PSD dual multipliers and uses box bounds on any remaining dual residual; the included free-point unit test is not an interacting SDP solution. A real solver plus the existing vacuum moment constraints must supply the affine blocks, equality constraints and dual multipliers. No interacting 3D vacuum SDP is included or claimed solved.

The extension to products of loops uses the chain rule for Gamma, and is demonstrated by the open graph. Infinite-volume pointwise momentum bounds additionally require thermodynamic spectral identification and control of spatial covariance tails or rigorous momentum localization. No such tail certificate is supplied here.
