# Locally weighted harmonic covariances

Fix $0<j<4$, put $h=2+j$ and use the operators and cell conventions of [the energy proof](energy.md). We take the joint limit $L,S\to\infty$ in cell-translation invariant ground states. In particular one may take the normalized projector onto the ground space. Let
$$
 W_i=(S_i^x,S_i^y,Z_i)/S,\qquad
 \xi_\phi=(\cos\phi,\sin\phi,0)\text{ at every site},\qquad
 \Phi=\{m\pi/3:0\le m<6,\ m\text{ integral}\}.
$$
Write $Y_{x,a}$ for the 20 rows based at cell $x$, ordered as the two groups of eight planar tetrahedron rows followed by the four site rows $\sqrt{h/S}\,Z_i$. In the cell Fourier convention let $F_\phi(k)$ be the $16\times4$ tangent matrix from Section 1 of the energy proof. Thus if its stencil uses site entries at offsets $r$, their matrix coefficients are multiplied by $e^{ik\cdot r}$. Write $dk$ for normalized Haar measure on the momentum torus dual to the cell lattice $F$.

## Lemma

For the normalized ground projector set $\pi_\phi=1/6$ on $\Phi$. For general translation invariant ground states, pass to any subsequence on which the local moments of $W$ converge. Their limiting law is supported on the six configurations $\xi_\phi$, and $\pi_\phi$ are its probabilities. For any fixed local polynomial $f(W)$ and fixed rows and displacement,
$$
 \lim\langle Y_{0,a}\, f(W)\,Y_{r,b}\rangle
  =\sum_{\phi\in\Phi}\pi_\phi f(\xi_\phi)
       \int e^{-ik\cdot r} [G_\phi(k)]_{ab}\,dk .                \tag{C1}
$$
Away from $k=0$, the only momentum where $A_\phi=F_\phi^*F_\phi$ is singular, set
$$
 Q_\phi=\frac{\sqrt h}{2}A_\phi^{-1/2},\qquad
 P_\phi=\frac14 Q_\phi^{-1},\qquad
 G_\phi=
 \begin{pmatrix}
 F_\phi Q_\phi F_\phi^* & i\sqrt h\,F_\phi/2\\
 -i\sqrt h\, F_\phi^*/2 & hP_\phi
 \end{pmatrix}.                                                 \tag{C2}
$$
Thus the limiting **ordered** quadratic moments are those of rows $(F_\phi q,\sqrt h\,p)$ with canonical covariances $Q_\phi,P_\phi$ and cross covariances $iI/2,-iI/2$ respectively. All the displayed symbols are integrable by the bound on the smallest singular value in the energy proof. The values at a single momentum are immaterial.

Fixed products of normalized spin components may also occur to the left or right of the two rows in (C1). Evaluate them at the same $\xi_\phi$. In particular, a term containing $m>2$ rows and fixed local polynomial factors, divided by $S^{(m-2)/2}$, has expectation tending to zero. Indeed each interior row divided by $\sqrt S$ is a linear function of $W$ vanishing on all six configurations.

## Proof

**Classical measures with two row insertions.** Each row has bounded second moment by (3), (1), positivity and translation invariance. The entries of $W$ are contractions, their commutators are $O(1/S)$ in norm and each on-site sum of squares is $1+1/S$. Use $\alpha,\beta$ for full row labels including their cells, allowing an extra label with row the identity. Along a further subsequence form all limits
$$
 T_{\alpha\beta}(f)=\lim\langle Y_\alpha f(W)Y_\beta\rangle .
$$
A diagonal choice on monomials suffices. Cauchy–Schwarz bounds the error from changing the order within $f$ by $O_f(1/S)$, so the variable in the limit is commutative. Moving outside polynomial factors next to $f$ costs $O_f(S^{-1/2})$ in expectation, since $[Y_\alpha,f(W)]$ has that operator norm bound and the other row has bounded second moment. If a polynomial remains beyond the other row, commute it past that row as well, using the same operator bound.

These limits define a positive matrix of finite measures on the product of unit spheres indexed by the infinite lattice. Here are details of this representation. Give formal vectors $e_\alpha f$ the semidefinite inner product
$$
 (e_\alpha f,e_\beta g)=T_{\alpha\beta}(\bar f g)
$$
by positivity of the original Gram matrices. Quotient out the null space and complete. Multiplication by each real coordinate acts as a self-adjoint contraction, since inserting the corresponding spin contraction on the left of any vector $\sum_\alpha f_\alpha(W)Y_\alpha$ cannot increase its state norm. These multiplications commute and satisfy the unit-sphere equations. Their joint spectral measure between $e_\alpha 1$ and $e_\beta 1$ represents $T_{\alpha\beta}$. We use the same symbol $T$ for these measures. Translation covariance follows from the original states and uniqueness on continuous functions by polynomial approximation.

The identity-identity entry is a probability law $\nu$. Equation (2) of the energy proof, $\langle Z_i^2\rangle=O(S)$ and countability imply that $\nu$ lives on configurations with a single planar direction everywhere. The singleton sixth moment from Section 5 there, using [the angular gap](angle.md), forces this direction into $\Phi$. When the state is the normalized ground projector, using the cyclic coordinate permutation $\sigma$ that sends labels $1\to2\to3\to1$ and transforming $S_i^+\mapsto e^{i\pi/3} S_{\sigma i}^+$, $Z_i\mapsto Z_{\sigma i}$ preserves the Hamiltonian. Indeed the bond phase on the permuted bond is $e^{2\pi i/3}$ times its original phase. This transformation is implemented by permuting sites and rotating their local spins, so the projector is invariant and the six probabilities are equal.

For two actual rows,
$$
 T_{\alpha\beta}(f)-T_{\beta\alpha}(f)
 =\lim\langle f(W)[Y_\alpha,Y_\beta]\rangle
 =i\sum_{\phi\in\Phi}\pi_\phi f(\xi_\phi) C_{\phi,\alpha\beta}.
                                                                    \tag{C3}
$$
The first equality uses the same $O_f(S^{-1/2})$ commutator bound. For the second, $[Y_\alpha,Y_\beta]/i$ is linear in $W$ and $C_\phi$ is this linear function evaluated at $\xi_\phi$. The planar-planar block vanishes there because $Z_i/S=0$ on these configurations. The identities $[S_i^x,Z_i]/i=-S_i^y$, $[S_i^y,Z_i]/i=S_i^x$ give the cross block. In particular the Fourier symbol $\sum_r e^{ik\cdot r} C_{\phi,(0,a),(r,b)}$ is
$$
 C_\phi(k)=\sqrt h\begin{pmatrix}0&F_\phi(k)\\-F_\phi(k)^*&0\end{pmatrix}.    \tag{C4}
$$
Equation (C3) holds as an identity of measures because polynomials determine them.

**Saturation at the six atoms.** At the atom $\xi_\phi$ the row matrix $T(\{\xi_\phi\})$ is positive and translation invariant. Hence
$$
 T_{(0,a),(r,b)}(\{\xi_\phi\})=\int e^{-ik\cdot r}\,dM_{\phi,ab}(k)
$$
with $M_\phi$ a positive $20\times20$ matrix measure. Explicitly, on increasing primitive cubes $\Lambda$ take densities with entries
$$
 \frac1{|\Lambda|}\sum_{x,y\in\Lambda}
 e^{ik\cdot(y-x)}T_{(x,a),(y,b)}(\{\xi_\phi\}).
$$
They are positive with constant integrated trace. Each Fourier coefficient converges by the overlap fraction of a cube and its fixed translate, yielding the asserted measure by weak compactness. Transposing the full row kernel sends $M_\phi$ to the positive measure $M_\phi^\sharp(dk)=M_\phi(-dk)^t$ with the same trace mass. Equation (C3) implies
$$
 M_\phi-M_\phi^\sharp=\pi_\phi i C_\phi(k)\,dk .
$$
For positive matrices $X,Y$ with $X-Y=D$, one has $\operatorname{tr}X\ge\operatorname{tr}D_+$, where $D_+$ is the positive part. Indeed on the positive spectral subspace of $D$ the trace of $X$ dominates that of $D$, and off it $X$ has nonnegative trace. Equality forces $Y$ to annihilate the positive subspace and $X$ to annihilate its complement by positivity, so $X=D_+$. Apply this to the absolutely continuous densities. Singular mass can only increase the trace. Consequently
$$
 \int\operatorname{tr}dM_\phi
 \ \ge\ \pi_\phi\int\operatorname{tr}(i C_\phi(k))_+\,dk
 =\pi_\phi\sqrt h\int\operatorname{tr}\sqrt{A_\phi(k)}\,dk
 =8\pi_\phi\min g ,
$$
since the positive eigenvalues are $\sqrt h$ times the nonzero singular values of $F_\phi(k)$ and $g(\phi)=\Delta E(\phi)-e_{\rm cl}$ is minimal on $\Phi$.

On the other hand the total mass of the 20 diagonal measures at one cell is
$$
 \lim\sum_a\langle Y_{0,a}^2\rangle
 =8\lim\langle Q\rangle=8\min g
$$
by (1) and (3) of the energy proof, with four sites per cell. All six lower bounds therefore saturate. No diagonal mass of actual rows remains away from these configurations, hence no off-diagonal row mass there by positivity. All singular momentum parts at the atoms vanish and the densities are exactly $\pi_\phi(i C_\phi)_+$. Finally
$$
 (i C_\phi)_+=\tfrac12(|i C_\phi|+i C_\phi)=G_\phi
$$
by (C4) and $F_\phi A_\phi^{-1/2}F_\phi^*=(F_\phi F_\phi^*)^{1/2}$ at full column rank. This proves (C1) on every further convergent subsequence and hence along the stated limits.
