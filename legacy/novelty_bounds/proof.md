# Improved SU(2) block bounds from elementary spin-network coefficients

This supplement uses the Casimir, Fourier algebra, Haar normalization, recursive reference vacuum, complete Schur complement and rank-one Ky Fan compiler of the preceding cubic report. The estimates apply to the original Hamiltonian and its physical subspace with every admissible link label and intertwiner. $L\ge6$. Write $x_p=\operatorname{Tr}(U_p)/2$, $\chi_p=2x_p$, $\alpha=r/3$ and $P=1_{h=3}$. Define $p_j=\sup_e\sum_{X\ni e}\|h f_{j,X}\|_{\cal A}$ and the root majorant $k_j\ge 2p_j/3$ as in the preceding report. The uniform row results are obtained by two independent orientation choices.

## Fourier blocks as matrices

A single physical Fourier block has representation dimension $d_\pi=\prod_e(2j_e+1)$. Its scalar function is $\mathrm{Tr}(T\pi(U))$, with $\|f\|_{L^2}=\|T\|_{\rm HS}/\sqrt{d_\pi}$, $\|f\|_{\cal A}=\|T\|_1$. A spin network with one-dimensional invariant intertwiner spaces at its vertices has coefficient matrix proportional, after unitary recouplings, permutations and dualizations, to the tensor product of the vertex invariant tensors matricized from the incoming edge factors to the outgoing ones. This follows by writing out each matrix index in the gauge invariant contraction: each index of an edge matrix belongs to exactly one endpoint. For bivalent/trivalent admissible vertices the vertex tensor is unique; its matricization with all edges on one side is a vector or covector of rank one. If exactly one edge with dimension $d$ is on a side, invariance implies the positive one-leg reduced matrix commutes with the irreducible representation. It is a positive scalar times the identity, so rank is $d$. The positive singular values are equal at each vertex and thus in their tensor product. If $R$ is the product of these local ranks,
$$
\|f\|_{\cal A}=\sqrt{R d_\pi}\,\|f\|_2 .
$$
Only simple bivalent graphs and the two trivalent junctions below require this equality. The general high blocks retain all multiplicities and use only Plancherel. The representation-theoretic dictionary is the spin network basis of J. Baez, *Spin Network States in Gauge Theory* (1996), https://arxiv.org/abs/gr-qc/9411007 . The rank budgets and new projected operator estimates below are derived here.

For positive-axis orientation, $R(x_p)=4$, $R(S_p)=9$, $S_p=x_p^2-1/4=\chi_{j=1}(U_p)/4$, hence $\|\chi_p\|_{\cal A}=8$, $\|x_p\|_{\cal A}=4$, $\|S_p\|_{\cal A}=27/4$. For a bipartite orientation (arrows even to odd) every block of this simple type has $R=1$, giving $4,2,9/4$ respectively. In either orientation the Casimir and product estimates are unchanged: on each fixed edge use one fixed left-invariant generator basis for both factors of $\Gamma$, after reorientation conjugating the Hamiltonian by Haar-preserving inversion. In particular, for $f_1=\alpha\sum x_p$, the first root bound is $k_1=t$ with $t=32r/3$ (positive axes) or $16r/3$ (bipartite).

## Common input and output shell

For $B_j=2\Pi\Gamma(f_j,\cdot)$ the product rule and the equality of the input/output electric energies give the exact identity
$$
PB_jP=P M_{h f_j}P .
$$
The input norm is $\|\sum a_p\chi_p\|_{\cal A}=\|\chi\|_{\cal A}\sum|a_p|$, since distinct faces have disjoint Fourier labels. Thus operator norm on this subspace is the ordinary induced column sum. Consider one Fourier block $v_\pi$ of one rooted interaction $(h f_j)_X$ and one input face $p$. Center parity demands that $\partial q=\text{parity}(\pi)+\partial p$ for every output $q$. Distinct faces have distinct boundaries, so there is at most one $q$. For $p\ne q$, $\|\chi_p\chi_q\|_2=1$ by a private edge Haar integral on each face; for $q=p$, $\chi_p^2=1+\chi_{j=1}(U_p)$ so its projection onto the only nonconstant block has norm one. All contributing nonconstant $\pi$ meet at least three of the four edges of $p$ and have $d_\pi\ge64$. For identical faces the four spin-one edges give $d_\pi=81$. For faces sharing one edge there are six outer spin-half edges. For edge-disjoint faces there are eight spin-half edges. Consequently
$$
 |\langle\chi_q\chi_p,v_\pi\rangle|\le\|T_\pi\|_1/8 .
$$
If a thermodynamic interaction label has become larger than the actual Fourier support, it still contains the actual support. For each contributing block $1\le\tfrac13\sum_{e\in p}1_{e\in X}$. Summing in $X,\pi$ and then the unique $q$ gives
$$
 \|PB_jP\|_{{\cal A}\to{\cal A}}\le (4/3)(1/8)p_j=p_j/6\le k_j/4 .
$$
This replaces the former bound $3k_j$. Applying a Hilbert norm estimate to the untested high complement would not justify this result; the projection identity and the per-Fourier-label selector are essential.

## Exact first shell emission; second vacuum layer

For each unordered pair of edge-neighboring faces denote $z$ the normalized six-edge outer trace and $Y=x_px_q-z/4$ the block carrying spin 1 on the shared edge. The old exact identities give
$$
 hf_2=\alpha^2\left[-\sum_p S_p+\tfrac12\sum_{p\sim q}(3z/4-Y)\right],\quad
 B_1\chi_p=\alpha\left[-4S_p+\sum_{q\sim p}(3z/4-Y)\right] .
$$
On the second equality the vacuum component has already been removed. Both sides of every summand have explicit Haar and Fourier norms. $\|z\|_2=1/2$, $\|Y\|_2=\sqrt3/8$, $d_z=64,d_Y=192$. Hence $\|z\|_{\cal A}=4\sqrt{R_z}$ and $\|Y\|_{\cal A}=3\sqrt{R_Y}$. The two labels differ at the shared edge, and
$$
 \|3z/4-Y\|_{\cal A}=3(\sqrt{R_z}+\sqrt{R_Y}).
$$
There are 12 neighbors per face; 42 unordered overlapping pairs contain a given root edge in their union. In positive-axis orientation, for a root edge the pairs $(R_z,R_Y)$ consist of 28 copies of $(16,16)$ and 14 of $(4,12)$. For a fixed source face the multiplicities are 8 and 4. These counts follow by applying the local rank rule to the six exterior edges and, for $Y$, the shared spin-one edge. The independent finite geometry program enumerates all contributing pairs in the box of vertex anchors $[-2,2]^3$ and verifies both counts. All these graphs lift isomorphically from $L\ge6$; no term winds around a torus. Using $\sqrt{12}<7/2$ gives
$$
 p_2/\alpha^2\le27+28\cdot12+14\tfrac32(2+7/2)<480,
 \quad \|QB_1P/3\|\le
 \frac{27+8\cdot24+4\cdot3(2+7/2)}{3\cdot8}\alpha
 <(3/8)t.
$$
For bipartite orientation all these ranks equal 1, giving
$$
p_2\le135\alpha^2,\qquad \|QB_1P/3\|\le81\alpha/(3\cdot4)=(27/64)t .
$$
These are upper estimates for actual norms of $f_2$ and the projected column; recombinations between different interaction labels need not saturate them.

## New all-order majorant

Write $b=1/32$. As before $\|PB_1Qh_Q^{-1}\|\le b t$. In the bipartite orientation the column return proof has factor $4$ from the output $\chi$ instead of $8$, and $t$ halves, so $b$ is unchanged. An arbitrary high-column Fourier block has at most two output plaquettes, individual overlap bound $\tfrac12/\sqrt{64}$ with $x_q\chi_p$, and the overall $\alpha$ from the product rule after $h_Q^{-1}$. No support intersection condition is imposed on the arbitrary high-column input.

Let $(u,s)=(5/16,3/8)$ for positive axes and $(45/128,27/64)$ for bipartite orientation. The normalized vacuum recursion is dominated by
$$
 k=t-(1-u)t^2+k^2,\qquad k(0)=0 .
$$
Its first two coefficients are $1,u$; from the third on they are the positive self convolution. These bounds are valid for every reference order $m\ge3$, including the exact reference limit. Positive coefficients, the finite root for $r\le1/64$, and $k<d$ imply coefficient-summable Schur bounds. For example $k_j$ is coefficientwise no larger than the old Catalan coefficients for all $j$. Write $A=PBQh_Q^{-1},D=QBP/3,C_Q=QBQh_Q^{-1}$. Their separate majorants are $k-(1-b)t$, $k-(1-s)t$, $k$. Therefore a majorant on the entire low shell is
$$
W_d(t)=k/4+3\,[k-(1-b)t][k-(1-s)t]/(d-k).
$$
Remove its second coefficient (the complete signed matrix $S_2$ was taken out exactly) and its odd coefficients through degree 45; all remaining coefficients are nonnegative, so $[\mathrm{tail}]/r^4$ is largest at the largest $r$. The original parity proof works on all tori. On even tori higher odd terms also vanish but are retained. In the endpoint sign test use the old exact $S_2$ and bound
$$
 R_4(r,d)/r^4 + (\sup|f'|/9)(71/420+C_+r_*^2)<C_+,
 \quad f=1/4+4/(8-z)-24c(z).
$$
The cap is chosen at least $\max(3,3-(71/420)r_*^2+C_+r_*^4)$; convexity in $r^2$ yields the bound throughout the interval. The physical lower bound is $3-a r^2-C_-r^4$; original Ky Fan compiler pays another $16r^4$ at the implemented $\eta=r^4$. The upper bound from the exact finite vacuum needs no such penalty. In positive-axis orientation all rows apply to all $L\ge6$. In the bipartite orientation, rows apply directly to all even $L\ge6$; the periodic physical GNS gap equals the even-subsequence gap limit by the previously proved distributional and spectral-transfer theorem. This alone does not imply that the same finite endpoints hold on small odd tori. The even-to-all-volume passage can either use the GNS convergence modulus with a positive margin or the finite-order coefficient transplantation on odd tori described by the lead report.

The verifier computes endpoint bounds and successful/failed energy caps without using rounded scalar spectra. Supplementary tables are exact rationals (decimal columns are display aids). Baseline r=1/5000 had certified width $3.0567616\times10^{-9}$. Positive axes give width $3.30496\times10^{-10}$. For the bipartite calculation the width is $2.55488\times10^{-11}$, a factor $>119$. At $r=1/64$ the positive axes lower floor and upper ceiling are 2.98909917956306 and 3.01137838250115. The bipartite values are 2.99941936617805 and 3.00049785262063. The bipartite bound proves $m(r)<3$ on $0<r\le1/219$; the same endpoint test at $1/218$ fails. Fractional norm bounds, axis-rank counts and the chart can be independently rerun.

## Attempts retained

1. Keeping only the separate source-column and new $f_2$ bounds misses most of the large old $PB_4P$ estimate. The projected multiplication identity and parity selector supply the independent 12-fold reduction on direct terms.
2. Simple triangle estimates for six-edge traces give $p_2\le531\alpha^2$ and $\|D_1\|\le105t/256$ in fixed positive-axis coordinates. Explicit spin network ranks improve these to the reported budgets.
3. An attempted further reduction of the general $PB_jQh_Q^{-1}$ term via tracial overlaps encounters the possibility of distant parts of the high block annihilating the corresponding Fourier labels of the vacuum. The elementary shell parity argument proves boundedness for $PBP$, but does not by itself supply that improvement on the full complement; no such further gain was used.
4. The direct checkerboard convention on odd periodic lengths fails as a global change of orientation. The independent fixed-axis bounds remain valid there. The thermodynamic and even-volume claims have explicit hypotheses.

## Quantified odd-period transfer without a preassumed physical gap

Let the endpoint row use coupling $r_*$ and budgets $C_-,C_+$. For a given real $z$ in the lower/upper test interval, the degree-$j$ shell Schur matrix is a translation-invariant convolution in the orthogonal (Haar) basis $\chi_p$. Each column has the same Fourier norm on the shell up to the overall common factor $\|\chi_p\|_{\cal A}$ within either orientation. Thus ordinary matrix column sums can be compared directly across the two orientations. Each order-$j$ stencil connects the initial plaquette through at most $j$ additional edge-sharing plaquettes. The operators $h,h^{-1},P,Q,(1-zh_Q^{-1})^{-1}$ do not increase their carriers. Local contractions and all site coordinates through order $n$ therefore agree on an unwrapped box, and for $L>4n+12$ all those coefficients are identical to a sufficiently large even torus (a torus convolution can also decrease its column sum by coalescing displacements). Gauge orientations are simply an edge-coordinate change: the low basis itself is always the same elementary Wilson character indexed by face. Choose the reference truncation $m\ge n$ in the original total energy compiler; the low-degree coefficients match its exact reference limit.

The sum of operator norms, retaining orders $4,6,\ldots$ through $n$ and any not previously canceled odd terms, is bounded on the even torus by the full checkerboard $R_{45}(r,d)$. For the outstanding positive-axis high orders at the actual odd $L$ take $r'=1/60$, $k'=k'(32 r'/3)$ the **previous** unmodified Catalan small root, and $U_d=3k'+3(k')^2/(d-k')$. The fixed-axis positive majorant at $r'$ bounds the sum of coefficient norms also for every finite reference order, and $k'<d$ on the chosen spectral range. Therefore the total odd-volume error relative to $S_2$ obeys
$$
 R_{45}(r,d)+ U_d(60r)^{n+1}.
$$
This uses just the one odd high-order tail. No even-package high-order bound is being subtracted. Choose $n$ so the added term is strictly below both independent sign margins at $r_*$. All added terms divided by $r^4$ decrease when $r$ decreases (all the selected $n\ge4$). The analytic margins divided by $r^4$ increase or stay fixed, because all the old norm tails have positive coefficients and the scalar sign budget contains only $a+C_+r^2$. This establishes the corresponding endpoints uniformly on $0<r\le r_*$. Direct limits or an arbitrary external choice of finite-size modulus are unnecessary here. At $r_*=1/64$ selecting $n=267$, $L_0=1081$ suffices. At $r_*=1/5000$ take $n=7$, $L_0=41$. The positive-axis bounds remain valid for all $L\ge6$ including small odd periods.

## Independent reproductions

`independent.py` expands the modified Catalan function by Lagrange inversion and the binomial theorem, with a different rational rounding grid; it independently rebuilds all coefficient tails, verifies the scalar endpoint signs, fraction identities and outward rounding, and rejects five mutations. `odd_transplant.py` computes a sufficient $n,L_0$ with the unmodified positive-axis source radius. The JSONs preserve all fractions. Run from this directory:

```sh
python -O -B -S geometry.py
python -O -B -S bound_compare.py --denoms 5000 2380 1000 800 500 219 218 200 100 64
python -O -B -S independent.py
python -O -B -S odd_transplant.py
```

## Audit of linked fourth-order effective operators

For a set of distinct elementary faces whose mod-two sum is closed and contains a fixed face, all connected carriers of size at most six can be enumerated without a loop bound on unrelated open configurations. Starting with the fixed face, choose the least edge of its outstanding boundary. Any closed completion must add one of the other faces on this edge, and that choice is finite. Stop when the boundary vanishes or exceeds four times the unused face budget. In a nonempty closed set of size at most six a connected component must already have at least six faces: a face has four distinct neighbors along its boundary and a closed set of size five would have odd cardinality and hence fail the coordinate projection test below the winding threshold. A separated other component is thus impossible. The independent recursion visits 64 partial sets and yields exactly the two elementary cubes on opposite sides of the original face. In a six-distinct-plaquette path, completed edges have subsequently no magnetic insertion. Any nontrivial spin remaining there would have zero Haar overlap with the final vacuum after including the outgoing face, so all such components are excluded, also in intervening free resolvents diagonal in electric labels. Every outstanding boundary edge is then spin $1/2$. The free energy for a prefix is $3|\partial|/4$ and no tested denominator vanishes. The independent recursion changes the selected edges one face at a time and sums all $2\cdot5!=240$ orders, obtaining $-73/432$ once the common six-face Haar contraction $1/256$ with external unnormalized characters is inserted (the underlying six normalized traces have $1/1024$). Large torus size, or lifting via order locality, is required when using the pictured cube geometry.

**Disconnected components and the canonical effective Hamiltonian.** Merely asserting that the polar direct rotation tensor-factorizes would leave a gap. Let $E_x^0,E_x^1$ denote the vacuum and whole one-face subspaces of a component at zero coupling (energy 0 and 3), $T_x^0,T_x^1$ their individual normalized canonical embeddings into the corresponding perturbed exact spectral subspaces. In the product of independently invariant link-function spaces for two edge-disjoint components (they may share a vertex), define $T=(T_A^1\otimes T_B^0)\oplus(T_A^0\otimes T_B^1)$ on the direct sum comprising the free global one-face sector. This is an isometry onto the exact combined band for small couplings. Spectra and the effective Hamiltonian in these coordinates are additive. Interaction matrices on disjoint link sets preserve that product subspace including independent component invariances; no external Gauss channel is generated. The reference one-face space has no auxiliary unselected face contained solely in the union of at most three other faces: each of the four distinct edges of such an auxiliary face would require a distinct other face.

Write $P$ for the free band and $D=PT$. Relative to the two sectors, diagonal blocks of $D$ are positive (tensor products of positive overlaps). Write $v_x=P_x^1 V_x\Omega_x$ for the first-order vacuum emission. The offdiagonal overlaps through the first nonzero order are $-r^2|v_A\rangle\langle v_B|/9$ and its adjoint: vacuum going into the one-face shell has denominator $0-3$, and a one-face vector visiting the vacuum has denominator $3-0$. Thus $D=I+O(r^2)$ is Hermitian through degree two. Polar correcting $T$ to the global canonical isometry changes it by a unitary $I+O(r^3)$. Conjugating $3I+O(r^2)$ by this unitary has no effect through degree four. Vacuum energy is independently additive exactly. Möbius subtraction on at most three distinct faces can therefore assign zero connected matrix weights to all edge-disconnected shapes, including singleton plus dimer with inequivalent local second-order splittings. The same argument applies with independently variable amplitudes by replacing $r$ with a formal joint scaling. `kato_audit.py` tests three component configurations including a shared vertex and confirms all off-diagonal exchanges zero and every diagonal block equal to the separate vacuum-subtracted calculation. It uses the local electric kernel from the fourth-order supplement, and constitutes an independent geometry/sum audit, not an independent implementation of that differential kernel.

## Effective sixth-order certificate on all periods

For the sixth-order scalar rows use the certified global coercivity of the *Hermitian part* of the true infinite Schur matrix, proved independently by the weighted displacement argument. Write $g_s(z)$ for the $k=0$ true scalar row. For real $z$ in $[2.999,3.001]$, its result gives the form inequality $\mathrm{Re}\,S_\infty(k,z)\succeq g_s(z)I$, and $g_s'(z)<0$. The native scalar root enclosure calculations bound $g_s(l)\ge (C_6-\text{budget})r^6=:M$, $g_s(h)\le-M$ at the two endpoints. Here the positive coefficient $M/r^6$ is uniform on $0<r\le r_*$ for each row. It follows that for every $z\in[2.999,l]$ the Hermitian part has at least this same clearance at *every* momentum. This argument avoids applying a determinant perturbation bound at a multiple or nearly degenerate root.

On both signs of the periodic lattice take $L>4n+12$ and reference order $m\ge n$. Through total insertion degree $n$, finite $S_{L,m}$ and infinite $S_\infty$ have identical low-shell stencils on their common momentum points. The same holds in the actual finite vacuum limit $m=\infty$. At the positive-axis source $r'=1/60$, $d_0=1-2(3.01)/9$ and the old Catalan root $k'$ obeys $k'<d_0$. Let $J=3k'+3(k')^2/(d_0-k')$. Each of the two remaining high-order tails has induced column sum at most $J(60r)^{n+1}$. The Euclidean operator norm of the difference is at most $2\sqrt3 J(60r)^{n+1}$. Choose $4J(60r)^{n+1}<M$. Positive finite-volume Hermitian clearance then persists on the whole region through $l$. For $0<z<2.999$ the previously established positive-axis coarse all-volume lower bound already applies both to the exact and finite-reference operators. Cubic symmetry keeps the finite $k=0$ scalar real and one-dimensional, so the sign above $h$ and the sign at $l$ give the finite original upper bound. The original two-level compiler may therefore take $\tau=l,\,\eta=r^6/64$ and pays up to $16\eta$ for the lower certificate on all these volumes. Because $n+1>6$, the size test at $r_*$ works at every smaller $r$. No odd-period curvature or gauge-checkerboard assumption is imposed.

The values independently reconstructed in `sixth_transplant.py` (using the published strict residual margins) are $(n,L_0)=(11,57),(11,57),(12,61)$ for $r_*=1/10000,1/5000,1/2500$, respectively. The worst-case contributions consume about 0.90%, 44.26%, and 79.60% of their positive native endpoint margins. The potentially small momenta $k$ do not incur a separate high-order comparison error against $|k|^2$.

For the first derivative also used in the implicit function estimate, Cauchy on any radius $1/200$ circle centered at a real $z\in[2.999,3.001]$ remains inside the cap $\Re z\le3.01$. The odd/even transport estimate then gives $\|\partial_z(S_{L,m}-S_\infty)\|_2\le 800J(60r)^{n+1}$. The upper bound on negative slope of the finite scalar correction is accordingly controlled by the same chosen order (multiplying the unscaled discarded norm by 200), although endpoint exclusion and sign continuity require only the preceding value estimates. The estimates in the $k$-variable needed for the full GNS momentum-curvature statement are made on the stable infinite-lattice coefficients; no continuous momentum derivative on a finite discrete torus is assumed.

## Wider coupling interval: all-period first band and direct linked oracle through 1/48

Take $0< r\le1/48$. The fixed-axis root $k$ is below $253/1000$ along the entire path. The original extensive (unmodified Catalan) estimate still has $\rho=128r/3\le8/9<1$; the full-model finite-total-energy trial and Ky Fan compiler remain available. In 30 adjacent closed energy cells of length $1/400$ in $[25/8,16/5]$, `extension48.py` subtracts a norm bound on the entire second-order matrix and the positive-axis $R_{45}$ from the diagonal separation $z_{\rm low}-3$. Every remainder margin is $>1/100$ (minimum approximately $0.01526514$). Each cell has $k<d$ and thus covers all high electric labels and physical degeneracies. Along the path the vacuum/positive spectrum separation is at least $3(1-k)>2$, and the top of the three-state-per-momentum band and bottom of higher physical spectrum are separated by at least $3/40>1/16$. This proves first-band transport for all $L\ge6$ without invoking any unknown original gap. The preceding quasi-local proof works with the same $a_f=(1/16)/40=1/640$ sinc frequency and $T=R/8$. In detail $32\mathrm{e}r<2$ since $\mathrm{e}<5/2+(1/6)(4/3)<11/4$, all geometric constants in the previous broad interval then apply substituting the actual value of $r$. No volume independence of total magnetic norm or boundedness of the onsite term is assumed. `budget48.py` also checks the sufficient (very large) QAC dyadic size modulus by rational calculations; that choice is not needed for practical fourth-order certificates. The finite and infinite short-time first-band phases use the same short arc since $2<E<25/8$.

At $r=1/48$ the fixed-axis physical interval implies $m>2.9297$ for all sizes along the entire interval and the single-face Rayleigh upper at the endpoint is $54080075/17887717<3.02331$. The bipartite test gives lower physical $557018753/185794560$, original-Ky-Fan floor $185672731/61931520$, upper $69715741/23224320$. Since the native signs have strict margin, the following linked control transfers the latter certificate to all $L\ge2873$ using degree $n=715$ and $m\ge n$; direct bipartite signs already hold for all even $L\ge6$ and identify the same unique periodic-GNS limit. This endpoint construction does not assert a signed quartic coefficient nor a global-minimum momentum condition at $1/48$.

For arbitrary precision let the **positive-axis** auxiliary source be $r'=1/47$ (it is used for power series coefficients, not for a vacuum phase assumption). On the strip $\Re z\le13/4$ the complete complement has $d=5/18$, the source small root obeys $k'<259/1000$, and
$$
 W_d(r')\le 1190710471/1493284000<4/5 .
$$
Thus the operator-level tail of an $n$-truncated symbol is at most $(4/5)(47r)^{n+1}$. At $r=1/48$ the first $n$ for which this bound is $\le10^{-12}$ is 1301. This figure pays only the matrix approximation tolerance. In the general inverse/contour witnesses, the required spectral singular-value or determinant margin can force still higher order. For the older all-period native sign transfer, only the actual positive-axis tail is charged: its first $n$ terms coincide with the even-torus stencil, bounded by the entire old checkerboard quartic remainder. Equation $J(47r)^{n+1}<(\text{minimum margin coefficient})r^4$ yields $n=715$, $L_0=2873$ simultaneously for every $r\le1/48$. The actual endpoint consumes $2.2647\cdot10^{-7}$ of $2.2750\cdot10^{-7}$ available.

Use $2.8\le\Re z\le3.20$ for both lower and upper search predicates (upper contour strictly below 3.20). All first band energies lie in $(2.8,3.125)$ and no other positive energies lie below it, as above. The true analytic determinant at fixed $k$ is not identically zero, using a left-hand point $z=2$ where global drift Neumann inversion holds uniformly. The stable finite–infinite approximation and argument principle then identify roots in the strip and give a positive open momentum box for every strict upper target on $m$. The ball in $z$ of radius $.05$ remains below the cap 3.25; the generic Cauchy bound on $\partial_z S^{[n]}$ is $1+(4/5)/.05=17$. In three momentum coordinates measured in turns the derivative bound is $8(2n+4)(4/5)(47r)$ for each coordinate. These are for the truncated symbol; the previously stated full operator tail is appended once for each witness. The specialized $n\le2$ bounds follow instead from the closed formula for $S_2$ on this smaller domain. This supplies finite rational invertibility, positive winding and dyadic phase tests, with witnessed finite period $L_0=\max(6,4\max(n_-,n_+)+13,\lfloor1/(2 b_k)\rfloor+1)$, omitting the mesh term for a box centered at zero. All missing low directions remain in the complement. Dovetailing the rational contours, cut orders, phase bits, term and cell guards eventually finds each endpoint under positive margins. Generic calls on a real finite computer may be expensive. All returned bounds include a Ky Fan total-energy budget of at most $17\eta$, $\eta=\min(1/64,\epsilon/64)$ for general univariate tolerance $\epsilon$. The generated $m,L$ size of each witness controls absolute total-energy accuracy as before.

`wide48.py` gives an executable raw linked search over this interval and a fast analytic entry. The actual run at $r=1/48,\epsilon=1/250$ returned the sharp quartic enclosure, with width $20221/5308416$. A capped search forcing the generic route returned incomplete, and is preserved. The extended lower and upper linked predicate implementations were additionally run on their common test $r=1/10000,n=2$, excluding all momenta up to $2.9$ and certifying three roots on 60 determinant segments and a positive-width momentum box. The preliminary run using only the generic slopes, at the same small test, took 3583 lower cells and 1024 contour segments; inserting the proved explicit second-order derivatives reduced these to 1 cell and 60 segments, respectively. No 715- or 1301-order linked coefficient set was expanded to generate the fast endpoint. A separate all-torus explicit propagation modulus for prescribed precision is kept in `budget48.json`.

```sh
python -O -B -S extension48.py
python -O -B -S budget48.py
python -O -B -S wide48.py --r 1/48 --epsilon 1/250
python -O -B -S wide48.py --r 1/48 --epsilon 1/1000000000000 --force-generic --max-stage 1
```
