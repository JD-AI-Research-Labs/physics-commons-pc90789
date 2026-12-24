# The energy expansion and the scale of local order

## Result

Use the model, local axes, spin lengths and tori of [PC-90789, issue 5808](https://github.com/OpenRSI-Foundation/physics-commons/issues/5808). Write $j=j_a$, $N=16L^3$, $h=2+j$, $b=4-j$, $e_{\rm cl}=-h/2$, and $\Delta E$ for the harmonic integral in Milestone 2. For every fixed $j>0$, as $S,L$ become large independently,
$$
 \frac{E_0(L,S)}{N}
 = S^2 e_{\rm cl}+ S\min_\phi \Delta E(\phi)
   + O_j(1+S/L^2).                                               \tag{1}
$$
In particular this proves the first equality of Milestone 2 with either thermodynamic inner limit. The angular minimization can be treated separately.

In any ground state, average expectations over all translations by the face-centred cubic lattice $F$. With this convention the local-frame planar spins $X_i=(S_i^x,S_i^y)$ obey
$$
 \frac{\langle |X_i-X_\ell|^2\rangle}{S^2}
 \le C_j\left(\frac1S+\frac{d(i,\ell)^2}{S^2}\right)              \tag{2}
$$
where $d$ is graph distance. For a nonempty patch $P$ put $B_P=|P|^{-1}\sum_{i\in P}S_i^+/S$. For diameter $o(S)$, every joint limit of the moments of $B_P,B_P^\dagger$ as $L,S\to\infty$ is that of a unit complex number supported on the minimizing angles. In particular if only multiples of $\pi/3$ minimize, then $\operatorname{Re}\langle B_P^6\rangle\to1$. With the stronger inequality $\Delta E(\phi)-\min\Delta E\ge c_j(1-\cos 6\phi)$ the error is $O_j(1/S+L^{-2}+\operatorname{diam}(P)^2/S^2)$. These statements allow arbitrary ground-state choices. They give no thermodynamic long-range order at fixed $S$.

The proof develops the auxiliary-spin measurement and commutator method of the [triangular-lattice calculation](https://github.com/JD-AI-Research-Labs/physics-commons-pc90665). Here a single weighted commutator estimate also leaves control of the averages of spin differences at every smaller scale. All constants below may depend on $j$.

## 1. Exact squares and the harmonic integral

Set $a_n=2(\mathbf b_0-\mathbf b_n)$ for the offsets in the question. Then $a_0=0$ and $a_1,a_2,a_3$ form a primitive basis of $F$. Label sites by $(x,n)$ at $x+\mathbf b_n$, with $x\in F/L\mathbb Z^3$. Take the two tetrahedra based at $x$ to have sites
$$
 T_x^+=((x,n))_{n=0}^3,\qquad
 T_x^-=((x+a_n,n))_{n=0}^3 .
$$
Each site belongs to two tetrahedra. For each distinct pair of labels the two resulting neighbour displacements are opposite, of length $\sqrt2/4$, accounting for all six neighbours.

Use the equivalent phase Hamiltonian in the question. The planar bond matrix at phase $\gamma=e^{i\delta}$ is
$$
 K_\delta=(-h I+b R_\delta)/6,\qquad
 R_\delta=
 \begin{pmatrix}\cos\delta&-\sin\delta\\-\sin\delta&-\cos\delta\end{pmatrix}.
$$
Indeed $2J_\pm=h/6$ and $2J_{\pm\pm}=b/6$. Let $M$ be the real symmetric eight-dimensional matrix with these off-diagonal blocks and diagonal blocks $(h/2)I$. Its nullspace consists of constant planar vectors. To see this, diagonalize the three opposite-edge matchings of the tetrahedron. Their permutations are the three nonidentity double transpositions of four labels. On constants all signs are positive and $\sum_\delta R_\delta=0$. Each of the other three sign patterns is positive on one matching and negative on the other two. Thus its block is $(2h I+bR_\delta)/3$ for the positive matching. The two eigenvalues $j,(8+j)/3$ are strictly positive. In particular $|M^{1/2}X_T|^2$ controls every squared planar difference on $T$ by a fixed constant. Such real quadratic-form inequalities hold for operators by taking sums of squares.

With $Z_i=S_i^z$ and the eight planar entries on each tetrahedron grouped as $X_T$, define self-adjoint rows
$$
 Y_T=M^{1/2}X_T/\sqrt S,\quad Y_i=\sqrt{h/S}\,Z_i,\qquad
 Q=\frac1{2N}\Big(\sum_T|Y_T|^2+\sum_i Y_i^2\Big).
$$
In the sum of squares before division by $2NS$, the off-diagonal terms give $2H$ and the diagonal terms give $h\sum_i (|X_i|^2+Z_i^2)=hNS(S+1)$. Thus
$$
 H/N=S(S+1)e_{\rm cl}+S Q .                                     \tag{3}
$$
Let $n_\phi=(\cos\phi,\sin\phi)$, $t_\phi=(-\sin\phi,\cos\phi)$. For scalars $q_i$ write
$$
 (F_\phi q)_T=M^{1/2}(t_\phi q_i)_{i\in T},\quad
 A_\phi=F_\phi^tF_\phi,\qquad
 g_L(\phi)=\frac{\sqrt h}{2N}\operatorname{Tr}\sqrt{A_\phi}.
$$
Here and below the superscript $t$ on real matrices means transpose. In Fourier coordinates using the actual site positions, $A_\phi(k)$ has diagonal $h$ and off-diagonal entries
$$
 2t_\delta^{\rm bond}\cos(k\cdot(\mathbf b_m-\mathbf b_n)),
 \qquad t_\delta^{\rm bond}=t_\phi^t K_\delta t_\phi
 =-\frac{h+b\cos(2\phi+\delta)}6 .                               \tag{4}
$$
Each cosine comes from the two opposite displacements. In [Zhitomirsky et al., Eqs. (5)–(8)](https://arxiv.org/pdf/1204.0595) take their momenta $(k'_x,k'_y,k'_z)=(k_y,k_z,k_x)$ and labels $(1,2,3,4)=(0,1,2,3)$ in our notation. The three values of (4) at $\delta=0,2\pi/3,-2\pi/3$ are their $t_{xy},t_{yz},t_{xz}$ respectively, by the double-angle formulas. Their $C_{k'}$ therefore satisfies $A_\phi(k)=hI+2 C_{k'}$. The four eigenvalues of $\sqrt{h A_\phi(k)}$ are exactly their frequencies in units of $JS$. With normalized Brillouin-zone measure,
$$
 g(\phi)=\frac18\int\operatorname{Tr}\sqrt{h A_\phi(k)}\,dk
         =\Delta E(\phi)-e_{\rm cl}.
$$
The factor $1/8$ is one half divided by the four sites per primitive cell.

### Uniform grid estimates

In the cell Fourier convention, omitting the offsets from the phases, the two halves of $F_\phi(k)$ act on $v\in\mathbb C^4$ by $M^{1/2}$ applied respectively to $(t_\phi v_n)_n$ and $(t_\phi e^{ik\cdot a_n}v_n)_n$. This gauge has bounded first and second derivatives in $k$. The tetrahedron bound gives
$$
 \|F_\phi(k)v\|^2\ge c\sum_{n=1}^3
 (|v_n-v_0|^2+|e^{ik\cdot a_n}v_n-v_0|^2)
 \ge c'\rho(k)^2\|v\|^2,
$$
where $\rho$ is distance to the reciprocal lattice. Indeed the sum controls $\sum_n|1-e^{ik\cdot a_n}|^2|v_0|^2$ and all $|v_n-v_0|^2$. The only zero mode is the uniform vector at $k=0$ modulo that lattice. Its orthogonal complement there has a fixed gap for $A_\phi$.

The momentum grid may be taken as spacing $2\pi/L$ on $[0,4\pi)^3$, counting each character twice. The reciprocal lattice consists of $2\pi$ times integer triples of common parity. The grid average of $1/\rho$ away from its zeros is bounded, by counting $O((m+1)^2)$ points in shells of width $2\pi/L$ at shell number $m$. We will use
$$
 \sup_\phi |g_L(\phi)-g(\phi)|\le C L^{-2}.                        \tag{5}
$$
For details, write $\|D\|_*$ for the sum of singular values. The integrand up to a constant is $\|F_\phi(k)\|_*$, uniformly Lipschitz. In a grid cube centred at $k$ at distance more than twice the cube diameter from the zeros, its linear approximation has error at most $C L^{-2}/\rho(k)$. Indeed for full column rank matrices $D=U|D|$, $D'=U'|D'|$ the isometric polar factors satisfy
$$
 \|U-U'\|_{\rm F}
 \le 2\|D-D'\|_{\rm F}/(\sigma_{\min}(D)+\sigma_{\min}(D')) .
$$
Pair $U-U'$ with $D-D'$ in the real Frobenius inner product and use $I-\operatorname{Re}(U^*U')=(U-U')^*(U-U')/2$ with Hermitian real part. Also $\|D'\|_*-\|D\|_*$ lies between the pairings of $D'-D$ with $U$ and $U'$, by duality. Applying both bounds and Taylor expanding the matrix itself proves the error claim. The linear part integrates to zero on the centred cube. The bounded number of remaining cubes contributes only $O(L^{-4})$ by Lipschitz continuity. The shell estimate gives (5).

## 2. Upper bound with local spin truncation

For every $\phi$ we claim
$$
 \min\operatorname{spec} Q\le g_L(\phi)+C(1/S+1/N).               \tag{6}
$$
Introduce one canonical oscillator per site with coordinates $q_i,p_i$, $[q_i,p_\ell]=i_{\rm c}\delta_{i\ell}$, $i_{\rm c}^2=-1$. Use the centered Gaussian ground state of
$$
 \tfrac12\big(q^t(A_\phi+hP_0)q+h p^tp\big)
$$
where $P_0$ projects onto the normalized uniform mode. By real orthogonal diagonalization, a mode of stiffness $\lambda>0$ has variances $\sqrt{h/\lambda}/2,\sqrt{\lambda/h}/2$ and energy $\sqrt{h\lambda}/2$. Thus the energy per site without the additional positive term is at most $g_L(\phi)+h/(2N)$. Each site's $q,p$ variances are bounded uniformly in $L,\phi$. For $q$ this follows by bounding the Fourier blocks of the covariance by $C/\rho$ away from zero and using the shell estimate. The $p$ blocks are bounded even at zero. Consequently all fixed moments of each local number operator $\nu_i=(q_i^2+p_i^2-1)/2$ are bounded. For instance normal ordering the polynomial and pairing the centered Gaussian variables gives a fixed finite sum of products of bounded two-point functions, directly by differentiation of the Gaussian generating function.

At a site use right-handed spin axes $(t_\phi,z,n_\phi)$ in the local frame. Identify number vectors $|r\rangle$, $0\le r\le 2S$, with magnetic number $S-r$ along $n_\phi$, using positive raising coefficients. Apply at every site the channel that retains the compression to this subspace and replaces the discarded diagonal mass by $|0\rangle\langle 0|$. Explicitly on a one-site density matrix $\sigma$ this is
$$
 \sigma\longmapsto P\sigma P+\operatorname{Tr}((I-P)\sigma)|0\rangle\langle0|,
 \qquad P=\mathbf 1_{\nu\le2S},
$$
followed by the identification. It is trace preserving and completely positive by its Kraus operators $P$ and $|0\rangle\langle r|$ for $r>2S$. Its product over sites gives a valid trial state even for large volumes.

The transverse spin components divided by $\sqrt S$ have second moments, including cross-site products, equal to those of $q,p$ up to $O(1/S)$. Here is a local verification. Their one-site pullbacks are the compressed spin matrices extended by zero, since their vacuum means vanish. The raising coefficient $\sqrt{r(2S-r+1)}$ shows that the downward matrix element of the first component is $\sqrt{r/2}\sqrt{1-(r-1)/(2S)}$ for $1\le r\le 2S$, and zero beyond. The second component has the corresponding phase. The discrepancy from each oscillator ladder element is bounded by $C(r+1)^{3/2}/S$, also across and above the cutoff. Thus each pullback differs in state mean square by $O(S^{-2})$ from its oscillator variable, using the uniform third moment of $\nu+1$. Cauchy–Schwarz gives the stated product estimate for distinct sites. At one site the pullback of a product also includes the vacuum product expectation times $I-P$, of expectation $O(S^{-2})$ or smaller by the number moments. The resulting second-moment error is again $O(1/S)$.

The longitudinal spin is $S-r$ with uniformly bounded second moment of $r$ in the trial state. The constant parts cancel in every $Y_T$ because $M$ annihilates constants. The residual longitudinal parts therefore cost $O(1/S)$ in squared rows. Their cross terms with transverse components vanish by simultaneous oscillator parity, preserved by the channel, since the Gaussian is centered. The transverse rows reduce to $F_\phi q$ and $\sqrt h\,p$ in second moments with the error just proved. Summing per site proves (6).

## 3. Weighted lower bound

Let $q_0=\min\operatorname{spec}Q$ and take a ground state averaged over cell translations. Equation (6) gives $q_0\le C$. Positivity and the fixed number of site and bond types give $\langle Z_i^2\rangle\le CS$ and $\langle |X_i-X_\ell|^2\rangle\le CS$ on each bond. Use primitive integer cell coordinates, writing $x=(x_1,x_2,x_3)$ for $\sum x_na_n$. Define
$$
 D(R)=\max_{\substack{|x-y|_\infty\le 10R\\m,n\in\{0,1,2,3\}}}
   \frac{\langle |X_{x,m}-X_{y,n}|^2\rangle}{S^2},
$$
allowing representatives in the infinite lattice. The basic path bound would give $D(R)\le CR^2/S$. We improve it below.

Choose a dyadic integer $1\le R\le L/100$. All boxes used locally then embed in the torus. Choose a nonnegative Lipschitz function $f$ supported in $[-2,2]^3$, equal to one on $[-1,1]^3$, and set $w_x=c_R f(x/R)$ with $\sum_x 4 w_x^2=1$. Here $c_R$ is comparable to $R^{-3/2}$. Give the four site rows and both tetrahedron groups based at $x$ weight $w_x$, denoted by $w_i,w_T$ respectively. Let $W_s,W_t$ be the corresponding diagonal row matrices, with each tetrahedron weight repeated eight times. We have
$$
 \sum_{T,i\in T}w_T w_i
 =2-\tfrac12\sum_{T,i\in T}(w_T-w_i)^2
 =2-O(R^{-2}),                                                   \tag{7}
$$
since the sum of the two squared weights over incidences is four, and incident base cells are at most one step apart.

Take an auxiliary site $a$ in cell $(4R,0,0)$ outside the supports of all nonzero weighted rows. Measure its spin using the coherent positive operator density $(2S+1)|u\rangle\langle u|$ against normalized spherical area, with $|u\rangle$ highest along the unit vector $u$. Its integral is identity by rotation invariance and trace. Its vector first moment is $\mathbf S_a/(S+1)$. Indeed the $z$ moment is diagonal by rotations about $z$. In magnetic number $m$, the density of $(1+u_z)/2$ is beta with parameters $S+m+1,S-m+1$ by the symmetric product of $2S$ spin halves, giving mean $u_z=m/(S+1)$. Rotate for the other components.

Condition on $u$ by inserting this positive operator on site $a$ and normalizing the resulting state on the other sites. Denote the conditional expectation by $\langle\cdot\rangle_u$, its average by $\mathbb E$, the planar projection of $u$ by $v$ and $\langle X_i/S\rangle_u$ by $m_i$. Then $|v|,|m_i|\le1$. For every incident site in the weighted support and also for all four sites of the origin cell,
$$
 \mathbb E(v\cdot m_i)
 =\frac{\langle X_a\cdot X_i\rangle}{S(S+1)}
 =1-\frac{\langle Z_a^2+Z_i^2+|X_a-X_i|^2\rangle}{2S(S+1)}
 \ge 1-C(1/S+D(R)).                                              \tag{8}
$$

For a field of planar vectors $m$, define $F_m$ as $F_\phi$ with $t_\phi$ at site $i$ replaced by $(-m_i^y,m_i^x)$. Values outside the support may be taken to be zero. In what follows $P$ denotes an arbitrary real orthogonal projection on the tetrahedron row space and
$$
 H_P=\tfrac12\langle\|P W_tY_{\rm tet}\|^2\rangle ,
$$
where $Y_{\rm tet}$ collects all tetrahedron rows. We retain this nonnegative part of the energy. Translation invariance gives
$$
 q_0=\tfrac12\langle \|W_tY_{\rm tet}\|^2+\|W_sY_{\rm site}\|^2\rangle .
$$
Apply the uncertainty inequality to the remaining rows $(I-P)W_tY_{\rm tet}$ and $W_sY_{\rm site}$ in the conditional state. For any self-adjoint rows $U$, the real symmetric matrix $M_U$ of symmetrized second moments and the real skew matrix $C_{ab}=\langle[U_a,U_b]\rangle_u/i_{\rm c}$ satisfy $M_U\pm i_{\rm c}C/2\ge0$ by the Gram matrix and its conjugate. Taking traces on the two sign subspaces of $i_{\rm c} C$ gives $\operatorname{Tr}M_U\ge\|C\|_*/2$. The cross block of $C$ is $\sqrt h(I-P)W_t F_m W_s$. The trace norm of $C$ is at least twice the cross block's trace norm, since taking the off-diagonal part is contractive by taking half the difference between $C$ and its conjugate by a sign change on one row group. Hence
$$
 q_0\ \ge\ H_P+\tfrac{\sqrt h}2\,\mathbb E\|W_t F_m W_s\|_*
                  - C\operatorname{rank}(P)R^{-3}.               \tag{9}
$$
Here the removed matrix $P W_t F_m W_s$ has operator norm at most $C R^{-3}$ since $F_m$ has bounded row and column sums and each weight is $O(R^{-3/2})$.

### Why the polar test retains the full coefficient

For a fixed direction $n_\phi$ use as dual test the polar factor $U_\phi$ of the **whole periodic** $F_\phi$, taken zero on the kernel. Its operator norm is at most one. Every incidence $(T,i)$ has the same linear functional of $m_i$ in the Frobenius pairing $(U_\phi,F_m)$. To verify this, translations permute base cells, and inversion about $\mathbf b_0$ interchanges $T_x^+$ and $T_{-x}^-$ without changing labels. Flipping two coordinate signs about $(1,1,1)/8$ preserves $F$ in the cell displacements and permutes the four offsets by double transpositions. These permutations preserve each matching and thus commute, on planar blocks, with $M$ and $M^{1/2}$. The transformations just relabel the local spin variables, preserving their component indices. They act transitively on the incidences. The corresponding row and column permutations preserve $F_\phi$ and hence its canonical polar factor by uniqueness. The contribution at $(T,i)$ is the dot product of the column segment $(U_\phi)_{T,i}$ with $M^{1/2}$ applied to the vector supported in slot $i$ with value $(-m_i^y,m_i^x)$. Hence its coefficients are independent of the incidence. Their common value at $n_\phi$ is $\|F_\phi\|_* /(2N)$ by summing over the $2N$ incidences.

For each outcome put
$$
 \bar m=\tfrac12\sum_{T,i\in T}w_Tw_i m_i,\qquad
 n_\theta=\bar m/|\bar m|
$$
with any fixed direction at zero. Use $U_\theta$ in the weighted pairing. Linearity and the common value give
$$
 \tfrac{\sqrt h}2\|W_t F_m W_s\|_*
 \ \ge\ \tfrac{\sqrt h}2 (U_\theta,W_t F_m W_s)
 = |\bar m|\,g_L(\theta).
$$
By (7) and (8) we have $|\bar m|\le1$ and
$$
 1-\mathbb E|\bar m|\le1-\mathbb E(v\cdot\bar m)
 \le C(R^{-2}+1/S+D(R)).
$$
The functions $g_L$ are bounded. Combining with (6) at a minimizing angle, (9) yields, uniformly over projections,
$$
 H_P+\mathbb E[g_L(\theta)-\min g_L]
 \le C\big(\epsilon_R+\operatorname{rank}(P)R^{-3}\big),\qquad
 \epsilon_R=R^{-2}+1/S+D(R).                                    \tag{10}
$$
The term $1/N$ is absorbed by $R^{-2}$. We also obtain
$$
 q_0\ge \min g_L-C\epsilon_R                                    \tag{11}
$$
by taking $P=0$ in (9).

## 4. Control at successive length scales

All step lengths in this section use primitive cell coordinates. For a dyadic $1\le r\le R$ average the planar spin at each label over a cube of side $r$,
$$
 X^{(r)}_{x,n}=r^{-3}\sum_{a\in\{0,\ldots,r-1\}^3}X_{x+a,n}.
$$
Partition the base cells in $[0,R)^3$ into such cubes. Choose $P$ projecting onto constants within each cube, separately for both tetrahedron types and each of the eight rows, zero elsewhere. Its rank is $16(R/r)^3$. On this plateau every weight is $c_R$. Each cube gives $r^3$ times the squared row mean times $c_R^2/2$ in $H_P$. By translation invariance,
$$
 H_P=\frac{R^3c_R^2}{2S}\sum_{\pm}
     \left\langle \left|M^{1/2}X^{(r)}_{T_x^\pm}\right|^2\right\rangle
$$
for any $x$, with the averaged spins evaluated at the indicated sites. Since $R^3c_R^2$ is bounded below, (10) and the tetrahedron gap bound all nearest-neighbour differences of the averaged field. In the state seminorm $\|A\|_\omega=\langle A^\dagger A\rangle^{1/2}$, summed in squares for vector entries, we have
$$
 \big\|(X^{(r)}_i-X^{(r)}_\ell)/S\big\|_\omega
 \le C S^{-1/2}(\sqrt{\epsilon_R}+r^{-3/2})                       \tag{12}
$$
on every bond. In particular this holds up to a fixed factor for one primitive cell step at any label. One can change labels via a plus tetrahedron and go from $(x,0)$ via $(x+a_n,n)$ to $(x+a_n,0)$.

Each side-$2r$ average is the mean of eight translates of the side-$r$ average, shifted by at most $3r$ primitive steps. The norm of their difference after division by $S$ is at most
$C S^{-1/2}(r\sqrt{\epsilon_R}+r^{-1/2})$ by (12). Summing over dyadic $r<R$ bounds the difference from an individual spin to its side-$R$ average by $C S^{-1/2}(1+R\sqrt{\epsilon_R})$. Compare two such averages at cell separation at most $10R$ by (12) with $r=R$ along a path of $O(R)$ steps. Squaring the resulting estimate gives
$$
 D(R)\le (C/S)(1+R^2\epsilon_R).
$$
Take $R$ the largest dyadic at most $\min(\alpha\sqrt S,L/100)$, where $\alpha>0$ is fixed sufficiently small depending only on $j$. For large $S,L$ this is possible. The term $C R^2 D(R)/S$ is absorbed on the left. Consequently
$$
 D(R)\le C/S,\qquad \epsilon_R\le C(1/S+1/L^2).                  \tag{13}
$$
Using (12) at this same $R$ over a path of arbitrary length $d$ and the endpoint estimates gives
$$
 \|(X_i-X_\ell)/S\|_\omega\le C S^{-1/2}(1+d/R).
$$
Since the torus diameter is $O(L)$, this is (2) after squaring. Equations (5), (6), (11) and (13) prove (1) by (3).

## 5. Angular support of patch moments

Use the auxiliary measurement and the angle $\theta$ from Section 3 with $R$ chosen in Section 4. Equations (5), (10) and (13) imply
$$
 \mathbb E[\Delta E(\theta)-\min\Delta E]
 \le C(1/S+L^{-2}).                                               \tag{14}
$$
For each site $i$ of the origin cell put $A_i=S_i^+/S$ and $z=e^{i\theta}$. By (8) and the corresponding bound for $\bar m$, $\mathbb E|v-m_i|^2$, $\mathbb E|v-\bar m|^2$, $\mathbb E(1-|\bar m|)$ and $\mathbb E(1-|m_i|^2)$ are all $O(1/S+1/L^2)$, since $|v|,|m_i|,|\bar m|\le1$ and $1-|m_i|^2\le2(1-v\cdot m_i)$. By the triangle inequality through $\bar m$ and $v$, and $2(1-n_\theta\cdot m_i)=|n_\theta-m_i|^2+1-|m_i|^2$, the same bound holds for $\mathbb E(1-n_\theta\cdot m_i)$. Since $\|A_i\|\le1+1/(2S)$, both
$$
 \mathbb E\langle |A_i-z|^2\rangle_u\le C(1/S+1/L^2),\qquad
 \mathbb E\langle |A_i^\dagger-\bar z|^2\rangle_u
 \ \le C(1/S+1/L^2)
$$
where $|B|^2=B^\dagger B$. Replacing letters by scalars from the right, with Cauchy–Schwarz, proves moment convergence along every weakly convergent subsequence of the angle laws. The limits are supported on minimizers by (14) and continuity. Translation invariance gives the same single-site conclusion at any site of the same label. By (2), either $B_P$ or its adjoint differs from the corresponding operator at a representative site of $P$ in state seminorm by at most $C(S^{-1/2}+\operatorname{diam}(P)/S)$. For moments, commute any fixed number of letters past one another at operator-norm cost $O(1/S)$, since $[A_i,A_\ell^\dagger]=2\delta_{i\ell}Z_i/S^2$. Thus each difference can be moved to the right for the same Cauchy–Schwarz estimate. This proves the patch assertion by compactness, including for varying representative labels since there are only four.

For the quantitative assertion assume $\Delta E(\theta)-\min\Delta E\ge c_j(1-\cos6\theta)$. Equation (14) bounds $\mathbb E|z^6-1|^2$ by $C(1/S+L^{-2})$. Comparing $A_i^6$ to $z^6$ in the conditional state and averaging therefore gives $\|A_i^6-I\|_\omega^2\le C(1/S+L^{-2})$. The raising operators commute with each other, so
$$
 \|B_P^6-I\|_\omega^2\le C\delta_P,\qquad
 \delta_P=1/S+L^{-2}+\operatorname{diam}(P)^2/S^2.
$$
Also $\langle A_i^\dagger A_i\rangle=1+O(1/S)$ by the Casimir and $\langle Z_i^2\rangle\le CS$. The identity expressing the variance about the mean as half the mean pairwise squared difference, together with (2), yields $\langle B_P^\dagger B_P\rangle\ge 1-C\delta_P$. Commuting the adjoints and applying scalar Jensen to the spectral measure gives
$$
 \langle (B_P^\dagger)^6 B_P^6\rangle
 \ge \langle B_P^\dagger B_P\rangle^6-O(1/S)
 \ge 1-C'\delta_P .
$$
Expanding the squared seminorm of $B_P^6-I$ now proves the claimed real-part lower bound. The upper bound follows from the operator norm. This also applies to the whole torus when $L=o(S)$, where translation averaging leaves the observable unchanged. The order of limits required for the main task lies outside this patch estimate.
