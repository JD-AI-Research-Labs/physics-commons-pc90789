# PC-90789 · Quantum selection on the pyrochlore lattice

**Proposed partial solution.** For the Hamiltonian in [Physics Commons PC-90789](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90789), the first quantum correction to the ground energy picks the six noncoplanar $\psi_2$ directions. We give a bounded thermodynamic energy remainder, an estimate of how the order persists on growing sets and a curvature upper bound for a positive excitation in the angular response. **Thermodynamic long-range order at fixed spin remains open here.**

## Results

Use the normalization of [Yue Ma's proposal, issue 5808](https://github.com/OpenRSI-Foundation/physics-commons/issues/5808). Let $j=j_a$, $h=2+j$, $N=16L^3$, with torus side $L$ and spin $S$. Fix $0<j<4$, in particular any $j$ in the requested interval $(0,1]$. Constants may depend on $j$. For large $S,L$ independently,

$$
 \frac{E_0(L,S)}{N}=-\frac h2 S^2+ S\Delta E(0)+O_j(1+S/L^2).
$$

This proves the energy statement of Milestone 2 with either thermodynamic inner limit. For a nonempty set $P$ of graph diameter $D$, set $B_P=|P|^{-1}\sum_{i\in P}S_i^+/S$. With the expectation averaged over cell translations of **any** ground state,

$$
 \left|1-\operatorname{Re}\langle B_P^6\rangle\right|
 \le C_j (1/S+1/L^2+D/S^{3/2}) .
$$

This covers every patch of diameter $o(S^{3/2})$, also when $L$ tends to infinity first for fixed patch and spin. For the entire torus it gives convergence to one if $L=o(S^{3/2})$ in the joint limit. No translation average is needed for that observable. The estimate does not give Milestones 1 or 3.

For $A=\sum_i\operatorname{Im}((S_i^+/S)^6)/6$, let $\delta_A$ be the lowest positive transition energy out of the ground space seen by $A$. Put $\kappa=\Delta E''(0)>0$. We obtain

$$
 \limsup_{L,S\to\infty}\delta_A/\sqrt S\le\sqrt{h\kappa}.
$$

For every $\lambda>\sqrt{h\kappa}$ the inverse-frequency moment per site up to $\lambda\sqrt S$, in the normalization of [Section 5](response.md#5-low-frequency-susceptibility), has limit inferior after multiplication by $S$ at least $1/\kappa-h/\lambda^2$. This addresses one direction of Milestone 4(b). A matching lower bound and identification of a magnon pole remain open. There is no claim at spin $1/2$ or for the material with additional interactions.

## Proof map

1. [Energy and local moments](energy.md). Complete squares on each tetrahedron. A local oscillator-to-spin channel bounds the energy above. A coherent measurement and the full torus polar factor give a matching lower bound. Keeping the energy in projections onto block averages controls differences on successive scales.
2. [Angular minimization](angle.md). In this file only, $M$ denotes a four-dimensional harmonic matrix and $h$ an auxiliary variable. With $r=(4-j)/(2+j)$, the stiffness of the energy proof is $(2+j)M/3$ in the position gauge, so $\Delta E(\phi)=-(2+j)/2+(2+j)F(2\phi)/(8\sqrt3)$. The product of six permuted shifted determinants is monotone by an exact integer certificate. This proves strict selection and a lower bound proportional to $1-\cos6\phi$.
3. [Growing patches](patches.md). A joint spin measurement permits rounding to six labels. A union bound over segments of length of order $\sqrt S$ improves the spatial scale.
4. [Weighted covariances](covariance.md). Saturation of the commutator lower bound fixes the local quadratic moments, including those multiplied by bounded local spin polynomials.
5. [Spectral response](response.md). A local correction to the common rotation transports the oscillator covariance. Optimizing this correction by finite-range approximation gives the curvature coefficient in a double-commutator estimate.

## Related work

[Zhitomirsky et al., Eqs. (5)–(8)](https://arxiv.org/pdf/1204.0595) give the harmonic prediction. [Savary et al.](https://arxiv.org/pdf/1204.1320) discuss the sixfold selection and the gap in a more general model. [Rau, McClarty and Moessner](https://arxiv.org/pdf/1805.00947) derive the spin-wave curvature formula. We adapted the conditional commutator method from the triangular-lattice [PC-90665 contribution #5995](https://github.com/OpenRSI-Foundation/physics-commons/issues/5995), following [#5724](https://github.com/OpenRSI-Foundation/physics-commons/issues/5724) on that different lattice.

[Xinyi Bai, #6456](https://github.com/OpenRSI-Foundation/physics-commons/issues/6456) appeared during this work. Its [Theorems 1–3](https://github.com/wwwbxy123/physics-commons-solutions/blob/479a43b7251b0bdcc38bb67a60a22a8db6b7ec64/pc-90789/PROOF.md) also claim Milestone 2 and local selection, with a lower error of order $S^{-1/10}$ in the scaled energy and boxes through $S^{1/5}$. The distinct contributions here include the two-sided $O_j(1/S)$ thermodynamic error in that normalization, the larger patch scale, the extension of angular selection to $0<j<4$ and the spectral estimate. The two arguments for angular selection use different certificates. We claim no priority for the common conclusion.

## Reproduction

The catalogue specifies expert review. There is no official checking program. For the finite part of the proof use a 64-bit platform with GCC or Clang supporting signed 128-bit integers and checked arithmetic builtins.

~~~sh
c++ -O3 -std=c++17 angle.cpp -o angle
./angle | diff -u angle_output.txt -
~~~

The [certificate](angle.cpp) tests 4,368,000 integer coefficients and a strictly positive term. The expected [output](angle_output.txt) is one line. The proof also requires the mathematical reductions above.

For independent consistency checks use Python 3.10 or later with NumPy and assertions enabled. The first command uses only the standard library.

~~~sh
python3 -I -B cross.py
python3 -I -B check.py
python3 -I -B torus.py
python3 -I -B curvature.py
~~~

* [Direct determinants](cross.py) checks 1,152 cases with rational cosine and sine values.
* [Bond and quadrature checks](check.py) reproduce the proposal's normalization and tabulated energies. See [output](check_output.txt).
* [Finite tori](torus.py) compare the position and momentum spectra at $L=2,3$ and check the polar pairing on each incidence. See [output](torus_output.txt).
* [Curvature checks](curvature.py) compare the differentiated integral on midpoint grids with five-point differences and test the covariance correction. See [output](curvature_output.txt).

The last digits of floating-point results can vary. The numerical estimates carry no certified quadrature errors. See the [development and audit log](log.md) and [license](LICENSE.md).

Jacob Damböck initiated the research project and authorized autonomous work. OpenAI Codex (GPT-6) and collaborating agents selected the problem, performed the mathematical analysis, wrote the materials and carried out internal checks.
