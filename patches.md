# From local selection to growing patches

Here $0<j=j_a<4$ is fixed. Expectations refer to any torus ground state averaged over cell translations. As in [the energy proof](energy.md), let $A_i=S_i^+/S$, $B_P=|P|^{-1}\sum_{i\in P}A_i$ and $D$ be the graph diameter of a nonempty set $P$. For large $S,L$ we obtain
$$
 \left|1-\operatorname{Re}\langle B_P^6\rangle\right|
 \le C_j\left(S^{-1}+L^{-2}+D S^{-3/2}\right).                   \tag{15}
$$
This strengthens the quadratic distance estimate for large patches. In particular the normalized observable of [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/5808) tends to one for $L=o(S^{3/2})$, $L,S\to\infty$, **without** averaging the original ground state, since the full torus observable is translation invariant. The estimate deteriorates when $L$ goes to infinity first.

## A common classical field

At every site perform the spin coherent measurement of Section 3 of the energy proof, using the product of those positive operator densities. Its joint outcome law is a probability measure for any state, including entangled states. Denote the planar outcome by $U_i=u_{i,x}+\mathrm i u_{i,y}$, so $|U_i|\le1$. Write $\eta=S^{-1}+L^{-2}$. We will use
$$
 \mathbb E[1-\operatorname{Re} U_i^6]\le C_j\eta,\qquad
 \mathbb E |U_i-U_\ell|^2
 \le C_j\left(S^{-1}+d(i,\ell)^2/S^2\right).                     \tag{16}
$$

To see the transfer of moments, for $0\le m\le6$ the one-site operator integral with weight $U^m$ is
$$
 \frac{2^m(2S+1)!}{(2S+1+m)!}(S^+)^m.
$$
Indeed, let $n=2S$ and write $t=(1+u_z)/2$ and $\alpha$ for the azimuth. The measure is $dt\,d\alpha/(2\pi)$ and the coherent vector at down-spin count $r$ in the symmetric tensor basis has component
$\binom nr^{1/2} t^{(n-r)/2}(1-t)^{r/2} e^{\mathrm i r\alpha}$.
Multiplication by $U^m=(2\sqrt{t(1-t)})^m e^{\mathrm i m\alpha}$ in the projector integral leaves only row $r-m$, column $r$. The remaining integral is $\int_0^1 t^{n-r+m}(1-t)^r\,dt=(n-r+m)!\,r!/(n+1+m)!$. With the density factor $n+1$ and the two binomial factors this gives the stated matrix element.

Thus the operator integral differs from $A_i^m$ by $O(1/S)$ in norm, since the scalar ratio is $\prod_{l=1}^m 2S/(2S+1+l)$ and $\|A_i\|\le1+1/(2S)$. The same error works on products of six raising factors, even with repeated indices, by grouping them by site. In particular it works for the sixth power of their average on any $P$. The first bound in (16) now follows from the singleton case of the quantitative estimate in Section 5 of the energy proof, using [the angular gap](angle.md). For different sites the vector first moments give $\mathbb E\operatorname{Re}(U_i\overline{U_\ell})=\langle X_i\cdot X_\ell\rangle/(S+1)^2$. Use $|U_i|,|U_\ell|\le1$, equation (2) and $\langle |X_i|^2\rangle=S(S+1)-O_j(S)$ for the second bound. For coincident sites it holds trivially.

## Discrete labels

Round $U_i$ to a nearest sixth root of unity $V_i$, breaking ties measurably. Uniformly for $|u|\le1$,
$$
 \min_{v^6=1}|u-v|^2\le C(1-\operatorname{Re}u^6).
$$
For $|u|\le1/2$ the right-hand factor is bounded away from zero. Otherwise write $u=v\rho e^{\mathrm i\beta}$ with $|\beta|\le\pi/6$. Use $1-\operatorname{Re}u^6=1-\rho^6+\rho^6(1-\cos6\beta)$ to control $(1-\rho)^2+\beta^2$. Thus $\mathbb E|U_i-V_i|^2\le C_j\eta$. The distinct labels are at least one apart. For any two sites within graph distance $\lfloor\sqrt S\rfloor$, (16) and the squared triangle inequality give
$$
 \Pr(V_i\ne V_\ell)\le\mathbb E|V_i-V_\ell|^2\le C_j\eta .
$$
Subdivide a shortest path into at most $1+2d(i,\ell)/\sqrt S$ segments of this length or shorter. A union bound, without any independence assumption, gives a mismatch probability bounded by $C_j\eta(1+d(i,\ell)/\sqrt S)$. As $d(i,\ell)=O(L)$, the cross term $d(i,\ell)/(L^2\sqrt S)$ is $O(\eta)$. Using the diameter two of the unit disk and the rounding error at the two ends yields
$$
 \mathbb E|U_i-U_\ell|^2\le C_j\left(\eta+d(i,\ell)/S^{3/2}\right).
$$

Finally let $\bar U$ denote the average on $P$. The Taylor remainder of $u^6$ at $\bar U$ has modulus at most $15|u-\bar U|^2$ on the disk. In the average the linear term vanishes. The mean square about $\bar U$ equals half the mean pairwise squared difference. By the last display and (16),
$$
 \mathbb E[1-\operatorname{Re}\bar U^6]
 \le C_j(\eta+D/S^{3/2}).
$$
Transferring the sixth moment back to the spins proves (15).
