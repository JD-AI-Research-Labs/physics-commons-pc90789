# Strict minimization of the harmonic integral

For a fixed $0<r\le 2$ set $f=2\phi$, $\delta_i=2\pi(i-1)/3$ and $w_i=1+r\cos(f+\delta_i)$ for $1\le i\le3$. Color the opposite edge pair $0i,jk$ of a tetrahedron by $i$, where $\{i,j,k\}=\{1,2,3\}$. Define the real symmetric matrix $M$ by
$$
 M_{nn}=3,\qquad M_{nm}=-w_i\cos(\theta_n-\theta_m)
 \quad\text{for an edge of color }i.
$$
Take $\theta_n=\mathbf k\cdot\mathbf b_n$ and average over the Brillouin zone. Then
$$
 F(f)=\left\langle \operatorname{tr}\sqrt{M}\right\rangle
$$
is strictly increasing for $0\le f\le\pi/3$. Its only minima are $f=0\bmod 2\pi/3$. In the spin problem $r=(4-j_a)/(2+j_a)$, so these minima are exactly the six $\psi_2$ directions.

## Reduction to a polynomial inequality

The three vectors $2(\mathbf b_i-\mathbf b_0)$ form a primitive basis of the face-centred cubic lattice. Thus the relative phases $\theta_i-\theta_0$ are independent uniform modulo $\pi$. Changing a phase by $\pi$ conjugates $M$ by a diagonal sign matrix. We may set $\theta_0=0$ and use representatives in $[0,\pi)$. Relabeling sites $1,2,3$ gives all permutations of the three colors and preserves the phase measure. Consequently $F$ is invariant under $f\mapsto -f$ and $f\mapsto f+2\pi/3$.

The zero-phase matrix has eigenvalues $0,4-2r\cos(f+\delta_i)$ by the four sign characters of the Klein four group. The matrix at general phases is the real part of a diagonal unitary conjugate of this matrix, hence positive semidefinite. For $x\ge0$, integration by parts gives
$$
 \sqrt x=\frac1{2\pi}\int_0^\infty s^{-1/2}\log(1+x/s)\,ds.
$$
The integrands for the eigenvalues are nonnegative, and the averaged integral is finite since the trace of $M$ is 12. For each $s>0$ we can therefore compare the sum of the six logarithms of $\det(sI+M)$ obtained by permuting the weights. The subtracted $4\log s$ for each determinant is independent of the angle.

Put $h=2/r-1\ge0$, $z=2(1+h)s$, and $u=2(1-\cos f)\in[0,1]$. Multiplying $sI+M$ by $2(1+h)$ modifies its log determinant by an angle-independent constant. The diagonal becomes $6+6h+z$. The three rescaled weights in some order are
$$
 6+2h-2u,\qquad 2h+u\pm\sqrt{3u(4-u)}.
$$
Use $p=1-u$, $q=u$ and homogenize these expressions to degree one,
$$
 T=(6+6h+z)(p+q),\quad
 W_0=(6+2h)(p+q)-2q,\quad
 W_\pm=2h(p+q)+q\pm\sqrt{3q(4p+3q)}.
$$
Here $W_0$ denotes a weight, with the subscript distinguishing it from $W_\pm$. Let $(A_1,A_2,A_3)$ be an assignment of these three weights to the colors.

Introduce $x_i=\cos(\theta_0+\theta_i-\theta_j-\theta_k)$. For opposite edges of color $i$, their two cosine factors have sum of squares $1+x_jx_k$ and product $(x_j+x_k)/2$, by the cosine addition formulas. The sum over the four triangles of the product of their three factors is $1+\sum_{j<k}x_jx_k$. Indeed, on each triangle twice the product equals the sum of the three squared cosines minus one by the vanishing planar Gram determinant.

The product over all assignments is symmetric in the $x_i$. Sort them as $x_1\le x_2\le x_3$. Use the four nonnegative variables
$$
 (a,b,c,d)=\tfrac12(1+x_1,\ x_2-x_1,\ x_3-x_2,\ 1-x_3).
$$
They sum to one. For a homogeneous polynomial in them write
$$
 S=a+b+c+d,\quad X_1=a-b-c-d,\quad
 X_2=a+b-c-d,\quad X_3=a+b+c-d .
$$
Then $x_i=X_i/S$. Put $V_i=A_i^2(X_j+X_k)/2$. The rescaled determinant times $S^2$ is
$$
\begin{aligned}
 D(A)&=T^4 S^2-T^2\sum_i A_i^2(S^2+X_j X_k)\\
 &\quad-2T A_1A_2A_3\left(S^2+\sum_{j<k}X_jX_k\right)\\
 &\quad+2\sum_i V_i^2-\left(\sum_i V_i\right)^2 .
\end{aligned}
$$
The lines follow by expanding the determinant into the identity and transpositions, the two orientations of each triangle, and the three pairs of disjoint transpositions together with the six directed four-cycles.

## Finite coefficient certificate

Form $P=\prod_A D(A)$ over the six assignments, with multiplicities. At fixed location of $W_0$, the other two assignments exchange the sign of the radical. Write a determinant as $B+C\sqrt R$ with $R=3q(4p+3q)$. Their product is $B^2-RC^2$. Thus $P$ has integer coefficients since each $X_j+X_k$ has even coefficients. It has degree 12 in $(a,b,c,d)$ and 24 in $(p,q)$, homogeneous in each group, and total degree at most 24 in $(h,z)$.

The following coefficient statement is a finite integer computation. The supplied [angle.cpp](angle.cpp) verifies it directly. All coefficients of
$$
 Q=(b+c)(\partial_q-\partial_p)P
$$
are nonnegative. The coefficient of $b^5c^8p^{23}$ is positive. Multiplication by $b+c$ permits a short certificate even though the derivative alone has six negative coefficients in this representation.

Here are the exact loops for the computation. Omit $d,p$ by setting them to one after homogenization. For exponent indices $(A,B,C,H,Z,i)$ denote the coefficient of $a^A b^B c^C h^H z^Z q^i$ in $P$ by $P_i(A,B,C,H,Z)$. The omitted powers were $d^{12-A-B-C}$ and $p^{24-i}$. Missing coefficients are zero. With $H,Z$ suppressed define
$$
 L_i=P_i(A,B-1,C)+P_i(A,B,C-1).
$$
In $Q$ the coefficient with these indices and omitted powers $d^{13-A-B-C}$ and $p^{23-i}$ is exactly
$$
 (i+1)L_{i+1}-(24-i)L_i .
$$
Test this integer for $A+B+C\le13$, $H+Z\le24$, $0\le i<24$ with all indices nonnegative. This covers $\binom{16}{3}\binom{26}{2}\cdot24=4\,368\,000$ coefficients. The code computes the three conjugate products by polynomial operations, checks their degree bounds, and convolves them. In each factor $H+Z\le8$ and $i\le8$, allowing carry-free addition of the packed indices $625H+25Z+i$. Signed 128-bit integer addition, subtraction and multiplication of coefficients are checked for overflow. The only coefficient division is exact halving after testing parity.

Run on a 64-bit platform with GCC or Clang supporting signed 128-bit integers.

~~~sh
c++ -O3 -std=c++17 angle.cpp -o angle
./angle
~~~

The output is

~~~text
Positive 2991014, zero 1376986, negative 0. Strict term b^5 c^8 p^23 verified.
~~~

Along $p=1-u,q=u$ we have $Q=(b+c)\,dP/du$. This proves monotonicity when $b+c>0$ and by continuity on its boundary. For $b,c>0$ and $0\le u<1$ the stated strictly positive monomial gives a strictly positive derivative. These phases have positive measure. For example, take $(\theta_0,\theta_1,\theta_2,\theta_3)=(0,0.2,0.5,0.9)$ and a sufficiently small neighborhood in the three free coordinates. For $s>0$ all six determinants are positive. Their summed logarithms therefore increase strictly on a set of positive measure for every pair of distinct angles in the arc. Averaging over phases and integrating in $s$ proves the claim.

## A quantitative gap

For each fixed $0<r\le2$ there exists $c_r>0$ with

$$
 F(2\phi)-F(0)\ge c_r(1-\cos 6\phi)
$$

for every $\phi$. By symmetry take $f=2\phi\in[0,\pi/3]$. Restrict to a compact box of phases of positive measure inside the neighborhood just exhibited, with $b,c$ bounded below by a positive constant. On this box and $1\le s\le2$, $0\le u\le1/2$, the monomial $b^5c^8p^{23}$ bounds $Q$ away from zero. The positive denominator $(b+c)P$ is bounded above by compactness. Hence $d\log P/du$ has a uniform positive lower bound there. The other phase and spectral regions contribute nonnegative increments by monotonicity. Integrating the lower bound first along the angle parameter from zero to $\min(u,1/2)$ and then over the box and $1\le s\le2$, including the factor $1/6$ from averaging the six assignments, gives

$$
 F(f)-F(0)\ge C_r\min(u,1/2)\ge C_r u/2
$$

for some $C_r>0$. Finally $1-\cos(3f)=(1-\cos f)(1+2\cos f)^2\le 9u/2$, so $c_r=C_r/9$ suffices.
