# A spectral upper bound with the spin-wave curvature

Fix $0<j=j_a<4$, put $h=2+j$, and use the exact finite-volume Hamiltonian of [PC-90789](https://github.com/OpenRSI-Foundation/physics-commons/issues/5808). Define
$$
 A=\frac16\sum_i \operatorname{Im}\big((S_i^+/S)^6\big),\qquad
 \operatorname{Im} C=(C-C^\dagger)/(2\mathrm i).
$$
Let $\delta_A(L,S)$ be the smallest **positive** energy difference from the ground space to an eigenspace with nonzero matrix block of $A$ between the two spaces. If absent set it to infinity. We prove
$$
 \limsup_{L,S\to\infty}\frac{\delta_A(L,S)}{\sqrt S}
 \ \le\ \sqrt{h\,\Delta E''(0)} .                                 \tag{16a}
$$
This is a joint bound, in particular valid with $L$ tending to infinity first. For sufficiently large $L,S$ there is such a transition preserving crystal momentum and parity under rotation by $\pi$ about the local $z$ axes, since $A$ commutes with both symmetries. The operator responds to small common angular displacements at all six minima. The coefficient is the type-I curvature scale of [Rau, McClarty and Moessner, Eq. (1)](https://arxiv.org/pdf/1805.00947) for this model. Along a common orthogonal tilt the classical energy per spin is $-h S^2 \cos^2(\theta)/2$. Its curvature is $h S^2$, and the in-plane correction has curvature $S\Delta E''(0)$.

This gives a one-sided statement towards Milestone 4(b). The proof allows a smaller transition energy and spectral weight tending to zero. It does not isolate a magnon pole, give its residue or prove a lower gap bound.

## 1. Spectral comparison

Use the normalized trace on the ground space, denoted by $\langle\cdot\rangle$. Write $D_C=\mathrm i[C,\cdot]$ and $d(C)=\langle D_C^2 H\rangle=\langle[C,[H,C]]\rangle$ for a self-adjoint observable $C$. For any such $B$,
$$
 \delta_A |\langle D_B A\rangle| \le \sqrt{d(A)d(B)}              \tag{17}
$$
whenever the expectation on the left is nonzero. The ground-to-ground contribution vanishes by cyclicity. If the ground rank is $r_0$, the remaining commutator is bounded by $2/r_0$ times the sum of absolute matrix element products over pairs of ground and excited eigenvectors. A contributing pair costs at least $\delta_A$. Apply Cauchy–Schwarz with the energy difference as weight, since $d(C)$ is $2/r_0$ times the sum of squared matrix elements with this weight. This also proves existence of a positive transition when the expectation is nonzero.

The desired estimates, with $N=16L^3$, are
$$
 d(A)/N\to h,\qquad
 \langle D_B A\rangle/N\to1,\qquad
 \limsup d(B)/(NS)\le \Delta E''(0)+\varepsilon                 \tag{18}
$$
for a suitable family $B$ of fixed interaction range for each $\varepsilon>0$. We work along subsequences with local limits as in [the covariance lemma](covariance.md). The construction works for every mixture of the six angles.

## 2. Local generators and classical differentiation

Use normalized spins $s_i=\mathbf S_i/S$ in local axes. We also use $s$ for commuting classical variables. Write $x_i=(s_i^x,s_i^y)$ and $z_i=s_i^z$. Use symmetric ordering for real polynomials. Sums of translates on the torus have boundedly many terms meeting each given site. A generator $S b(s)$ acts on a fixed local polynomial by the classical derivation
$$
 \mathcal L_b f=\sum_i (\nabla_i b\times s_i)\cdot\nabla_i f
$$
up to a local polynomial with coefficients $O(1/S)$ and bounded degree and support. This statement includes two successive derivatives. Indeed $[s_i^\alpha,s_i^\beta]=\mathrm i\epsilon_{\alpha\beta\gamma}s_i^\gamma/S$. Apply the product rule and move variables into a fixed order. Each extra commutation costs another $1/S$. Only boundedly many terms occur for fixed range. Applying the derivation once more to a local polynomial with $O(1/S)$ coefficients preserves that estimate.

Near an equatorial unit spin use canonical coordinates $(\varphi_i,z_i)$ with $x_i=\sqrt{1-z_i^2}(\cos\varphi_i,\sin\varphi_i)$. Here $\dot\varphi_i=\partial_{z_i}b$ and $\dot z_i=-\partial_{\varphi_i} b$. In evaluating $d(A)$ use $a(s)=\sum_i\operatorname{Im}((s_i^x+\mathrm i s_i^y)^6)/6$. The Hamiltonian is $S^2$ times the classical bond polynomial. The two powers of $1/S$ from $D_A^2$ cancel this prefactor. At a uniform minimizing angle $\phi$, $\dot z_i=-\cos(6\phi)=-1$ and $\dot\varphi_i=0$. The classical energy restricted to the spheres is stationary there, with quadratic energy $h\sum_i z_i^2/2$ in these directions. Consequently the second derivative per site is $h$. The ordinary local limit in the covariance lemma yields the first limit of (18).

We use $B=S b(s)$ with
$$
 b(s)=\sum_i z_i+\sum_{i,j'} z_i\,
             \ell_{ij'}(x_i)\cdot(x_{j'}-x_i).                    \tag{19}
$$
Here $j'$ is a site, the coefficients are real planar polynomial vectors, covariant under cell translations, and vanish beyond some fixed range. The second term and its first derivatives vanish at constant planar configurations with $z=0$. The motion along such configurations is uniform rotation at unit speed, even at arbitrary common planar radius. Thus at a minimizing unit direction $\mathcal L_b a/N=\cos(6\phi)=1$, giving the second limit of (18).

On the spheres the motion linearized about this uniform rotation has the form
$$
 \dot q=L_{\phi+t}q,\qquad \dot p=-L_{\phi+t}^{\,\mathsf T}p,      \tag{20}
$$
where $q,p$ are the variations of $\varphi,z$ and the superscript on the matrix means transpose. In fact the quadratic part of the second term of (19) is
$\sum_{i,j'} p_i\,\ell_{ij'}(n_\phi)\cdot t_\phi\, (q_{j'}-q_i)$.
Here $n_\phi=(\cos\phi,\sin\phi)$, $t_\phi=(-\sin\phi,\cos\phi)$. At the six angles one can prescribe independently any real finite-range cell-translation invariant matrices $L_\phi$ with zero row sums. For $j'\ne i$ set the coefficient at each such angle to $(L_\phi)_{ij'}t_\phi$. Interpolate using real polynomials on the six planar points, for example products of squared distances to the other five points normalized at the chosen point. The diagonal is supplied by the difference in (19).

## 3. Why the quadratic computation gives the exact limit

In the notation of [the energy proof](energy.md), let $y_\alpha$ be a component of the classical rows $M^{1/2}x_T$ or $\sqrt h\,z_i$. Then $Y_\alpha=\sqrt S\,y_\alpha(s)$ and
$$
 H=\mathrm{constant}+\tfrac S2\sum_\alpha Y_\alpha^2 .
$$
For $m=0,1,2$ the polynomial $\mathcal L_b^m y_\alpha$ vanishes for any constant planar configuration at zero $z$, by invariance of this set. Hence it is a finite sum of polynomial multiples of rows $y_\beta$. To see this, subtract its value after setting all $z$ equal to zero and replacing each planar vector in the support by the same reference vector. Telescope each difference along a fixed local bond path. On a tetrahedron all planar differences are linear combinations of rows by the kernel description of $M$.

It follows that $D_B^m Y_\alpha$ is a sum of bounded polynomial coefficients times single rows $Y_\beta$ plus an error of operator norm $O(S^{-1/2})$. This uses the ordering estimate from Section 2, multiplied by $\sqrt S$. The rows have uniformly bounded state second moments, so such errors drop out of the expectation of the differentiated squares by Cauchy–Schwarz. In a product of two differentiated rows one can take the adjoint of the first factor, placing all coefficients in the middle. The weighted covariance lemma then evaluates the limit at each pinned direction. The row coefficients evaluated there act precisely on the linear variations of $y_\beta$, since the undifferentiated classical rows vanish there. They therefore give the linearization of $\mathcal L_b^m y_\alpha$. This is equivalently the $m$-th time derivative at zero of the linearized transported row. This last assertion follows by differentiating the finite-dimensional polynomial flow first in the initial perturbation and then in time.

Consequently $d(B)/(NS)$ tends along the subsequence to the mixture of the second derivatives of the following harmonic energies per site. Transport the row variations $F_{\phi+t} q(t),\sqrt h\,p(t)$ by (20), starting with the symmetric covariances in the lemma. Use half the sum of their variances divided by the number of sites. This argument uses only weighted two-row moments.

## 4. Minimizing the extra curvature

Use cell Fourier coordinates and normalized momentum measure $dk$. At nonzero momentum write
$$
 A_\phi(k)=F_\phi(k)^*F_\phi(k),\quad
 Q_\phi(k)=\tfrac{\sqrt h}2 A_\phi(k)^{-1/2},\qquad
 P_\phi(k)=Q_\phi(k)^{-1}/4 .
$$
Here $A_\phi$ is the stiffness, distinct from the observable $A$. Suppress $k$ below. Let $U_t$ solve $\dot U_t=L_{\phi+t}U_t$, $U_0=I$. The transported coordinate covariance is $Q(t)=U_t Q_\phi U_t^*$ and the other covariance is $Q(t)^{-1}/4$, by (20). The energy just obtained is
$$
 \frac18\int \operatorname{tr}
 \left(A_{\phi+t} Q(t)+\tfrac h4 Q(t)^{-1}\right)\,dk .
$$
With $Q(t)$ replaced by $Q_*=Q_{\phi+t}$ it is $g(\phi+t)=\Delta E(\phi+t)+h/2$. Pointwise the difference inside the trace is, after cyclic permutation,
$$
 \operatorname{tr}\big(A_{\phi+t}(Q(t)-Q_*)Q(t)^{-1}(Q(t)-Q_*)\big).
$$
This follows by expansion using $Q_* A_{\phi+t}Q_*=hI/4$. Thus the second derivative equals
$$
 \Delta E''(\phi)+\tfrac14\int \operatorname{tr}
       (A_\phi R Q_\phi^{-1} R)\,dk,\qquad
 R=L_\phi Q_\phi+Q_\phi L_\phi^*-Q_\phi'.                          \tag{21}
$$
In particular derivatives of the interpolating coefficients of $L_\phi$ have dropped out of the excess.

Here are bounds justifying this calculation. Write $\rho$ for distance to reciprocal zero. The tetrahedron gap bounds the quadratic form of $A_\phi$ above and below by constants times the same nearest-neighbor difference form, uniformly in $\phi$. Its first two angle derivatives are bounded in absolute form by a multiple of that form, by differentiating $F_\phi$ and using that both the tangent and its derivatives at fixed angle are common vectors on all sites. Thus $|A'_{ab}|\le C\sqrt{\lambda_a\lambda_b}$ in an eigenbasis of $A_\phi$ with eigenvalues $\lambda_a$. Differentiating $A_\phi^{1/2}A_\phi^{1/2}=A_\phi$ and then taking the inverse gives
$$
 (Q'_\phi)_{ab}=
 -\frac{\sqrt h\, A'_{ab}}{2\sqrt{\lambda_a\lambda_b}
                              (\sqrt{\lambda_a}+\sqrt{\lambda_b})}.
$$
By the grid estimates in the energy proof, $\|Q_\phi\|+\|Q_\phi'\|\le C/\rho$, and $\|Q_\phi^{-1}\|$ is bounded. The trace derivative of $\sqrt{A_\phi}$ is $\operatorname{tr}(A_\phi^{-1/2}A_\phi')/2$ by the same square root identity. Its next derivative is bounded by $C/\rho$. This proves twice continuous differentiability of $g$ by dominated convergence. For fixed finite filters $L_\phi$ the transported matrices and their first two time derivatives are bounded by $C_L/\rho$ for $Q(t)$ and by $C_L$ for $Q(t)^{-1}$ near zero time, with constants depending on the filters. In the squared difference divided by $t^2$ a bound is $C_L/\rho^2$, integrable in three dimensions. This proves (21). The [angular bound](angle.md) implies $\Delta E''(0)>0$, and symmetry gives the same curvature at the other minima.

The unconstrained choice $L_*=\tfrac12 Q_\phi' Q_\phi^{-1}$ makes $R=0$ and is bounded, since each entry in the eigenbasis is bounded by $C\sqrt{\lambda_b}/(\sqrt{\lambda_a}+\sqrt{\lambda_b})$. It is continuous away from reciprocal zero and respects complex conjugation under $k\mapsto-k$. Cut it off continuously to zero near that point, then approximate uniformly by trigonometric polynomials in the primitive phases. Symmetrize to preserve the reality property and subtract the value at zero. This last adjustment is at most the uniform approximation error and gives zero row sums on constants. The resulting matrices are Fourier symbols of admissible real finite-range filters. For a sequence with cutoff radius and uniform error tending to zero the symbols stay bounded and converge to $L_*$ away from zero. The integral error in (21) tends to zero by the same $C/\rho^2$ majorant.

Choose these filters to obtain excess at most $\varepsilon$ at all six minima, and implement them by (19). This proves (18) for every possible subsequential mixture. Now (17) and $\varepsilon\downarrow0$ yield (16a).

## 5. Low-frequency susceptibility

Put $\kappa=\Delta E''(0)>0$. For any fixed $\lambda>\sqrt{h\kappa}$ the inverse-frequency moment of $A$ in the indicated window obeys
$$
 \liminf_{L,S\to\infty}
 \frac{2S}{r_0 N}\sum_{g,e:\ 0<\omega_{eg}\le\lambda\sqrt S}
 \frac{|A_{eg}|^2}{\omega_{eg}}\ \ge\ \frac1\kappa-\frac h{\lambda^2}>0 .
$$
Here $g$ ranges over an orthonormal ground basis, $e$ over excited energy eigenvectors, and $\omega_{eg}=E_e-E_g$. Indeed Cauchy–Schwarz in the commutator sum with weights $\omega_{eg}$ for $B$ and their reciprocals for $A$ bounds the unrestricted expression from below by
$S|\langle D_B A\rangle|^2/(N d(B))$. Its limit inferior is at least $1/\kappa$ by (18) and arbitrariness of $\varepsilon$. Above the cutoff use $1/\omega_{eg}\le\omega_{eg}/(\lambda^2 S)$. The omitted contribution is at most $d(A)/(N\lambda^2)$, proving the bound.
