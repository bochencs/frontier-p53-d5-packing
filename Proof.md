# Five-dimensional periodic packings with 21 through 26 centers

## Theorem and normalization

Consider equal balls in \(\mathbb R^5\) with centers in exactly \(N\) distinct
cosets of \(LB\mathbb Z^5\), \(21\le N\le26\), \(L>0\), \(|\det B|=1\).
No primitivity of this period cell is required. Write \(\delta_5=\pi^2/(15\sqrt2)\),
the comparison density of \(D_5\). At every scale, for arbitrary real coset
representatives, the density \(\delta\) satisfies

\[
 \frac{\delta}{\delta_5}<\begin{cases}
 998/1000 &\text{for cubic cells},\\
 9997/10000 &\text{if }\|B\|_{\rm op}\le2501/2500.
 \end{cases}
\]

The norm here is induced by Euclidean length. The second assertion permits
shear as well as unequal axis lengths. The theorem neither constructs a
denser packing nor proves unrestricted optimality of \(D_5\).

Rescale all lengths so the ball radius is \(1/\sqrt2\) and the required center
distance is \(\sqrt2\). Integrating the last two coordinates of a unit ball
in polar coordinates gives \(V_d=2\pi V_{d-2}/d\); starting with \(V_1=2\)
gives \(V_5=8\pi^2/15\). Thus a rescaled ball has volume \(2\delta_5\).
The cell has volume \(L^5\); the density is the sum of the ball volumes per
cell divided by cell volume, by partition into translates of the cell. Thus
\(\delta/\delta_5=2N/L^5\).

Write the representatives as \(LBz_i/2\), with \(z_i\) defined modulo
\(2\mathbb Z^5\). For a distinct pair choose a representative \(w\) of their
difference in \([-1,1]^5\), and let \(t=|w|\) coordinatewise. The displacement
\(LBw/2\) is realized by two centers, whether or not it is the shortest
representative in the deformed metric. With \(\|B\|_{\rm op}\le b\),

\[
 \sqrt2\le (L/2)\|Bw\|\le (Lb/2)\|t\|,\qquad
 \|t\|^2\ge 8/(L^2 b^2).
\]

We now give a witness forcing some such pair to have \(\|t\|^2<s\).

## A continuous positive-definite witness

Work on \((\mathbb R/2\mathbb Z)^d\) with normalized Haar measure. For each
mesh parameter \(M\), `samples` gives an integer list indexed by \(0,\ldots,M\).
Reflect it evenly and periodically to obtain \(r\) on \(\mathbb Z/(2M)\).
For a letter \(k\) put \(r_k(j)=r(kj)\). The data are specified as integers;
no accuracy assumption on a trigonometric approximation is needed. Define

\[
 C_k(j)=\sum_{a\bmod 2M}r_k(a)r_k(a+j),\qquad
 u_k(j/M)=C_k(j)/C_k(0).
\]

Extend \(u_k\) linearly between consecutive grid points, with period two.
`correlations` checks that each signal sums to zero, the energy is positive,
the correlation sums to zero, and **every** inner product between cyclic shifts
equals the correlation at the corresponding difference. In particular it is
even. Here are two ways to pass from these integer identities to the continuum.

* A direct expansion gives
  \(\sum_j C_k(j)e^{-2\pi i n j/(2M)}=
  |\sum_j r_k(j)e^{-2\pi i n j/(2M)}|^2\) for all integers \(n\).
  Linear interpolation convolves the grid masses with the periodization of
  \((1-M|x|)_+\), a triangle equal on the line to \(M\) times the
  self-convolution of the indicator of \([-1/(2M),1/(2M)]\). Thus with
  characters \(e^{\pi i n x}\) the Fourier coefficients are
  \[
  \widehat u_k(n)=\frac{\operatorname{sinc}^2(\pi n/(2M))}{2M C_k(0)}
  \left|\sum_j r_k(j)e^{-2\pi i n j/(2M)}\right|^2\ge0,
  \quad \operatorname{sinc}(z)=\sin(z)/z,\quad\operatorname{sinc}(0)=1.
  \]
  The mean is zero and the series is absolutely summable.
* Equivalently let the step function \(g\) take value \(r_k(j)\) on
  \([j/M,(j+1)/M)\). The normalized inner product of \(g\) and its translate
  by \((j+\theta)/M\), \(0\le\theta\le1\), is
  \(((1-\theta)C_k(j)+\theta C_k(j+1))/C_k(0)\) by splitting each interval
  at the shifted jump. This is exactly \(u_k\). Hence at arbitrary real
  arguments the difference matrix is a Gram matrix of translates. This proof
  needs no Fourier inversion.

For a nonempty word \(w\) of letters 1, 2, 3, pad with zeroes to length \(d\),
set \(u_0=1\), and let \(U_w\) be the average of
\(\prod_{i=1}^d u_{w_i}(t_i)\) over distinct permutations of the padded word.
Thus `1122` denotes two factors of the first kind and two of the second, all
in different coordinates. With \(D=10000\), use the integer `coefficients`
\(c_w\) of the chosen row to form

\[
 F(t)=1+D^{-1}\sum_w c_w U_w(t).
\]

Each product has mean zero since at least one factor does, and is positive
definite: take tensor products of the Gram vectors, or multiply the separate
nonnegative Fourier coefficients. All \(c_w\ge0\), so \(F-1\) is positive
definite, \(F\) has mean one, and \(F(0)=1+\sum_w c_w/D\). It is even in
each coordinate, permutation invariant, and affine in each coordinate separately
on each mesh box. No product repeats a coordinate.

## The exterior, including all boundary boxes

The target for a row is \(F(t)\le0\) for every \(t\in[0,1]^d\) with
\(\|t\|^2\ge s\), where \(s=\texttt{s10000}/D\). We explain the integer
calculation in `vertices` and `check_boxes`.

1. Put \(A=\prod_{k=1}^{k_{\max}}C_k(0)>0\). At grid index \(j\) use the
   integers \(A C_k(j)/C_k(0)\), and \(A\) for letter zero. A padded word
   with multiplicities \(m_k\) has \(d!/\prod m_k!\) distinct permutations.
   Give each the weight \(c_w\prod m_k!\); the all-zero word has weight
   \(D d!\). Removing one **distinct** next letter recursively enumerates
   the permutations, merging equal remaining words by addition. The resulting
   integer \(V(j)\) equals \(D d! A^d F(j/M)\), including the constant term.
   The value at the origin is independently checked against the coefficient sum.
2. For each sorted vertex \(j\) use
   \(E(j)=\texttt{s10000}\,M^2-D\sum_i j_i^2=D M^2(s-\|j/M\|^2)\).
   All vertices with \(E\le0\) must satisfy \(V\le0\). There are
   \(\binom{M+d}{d}\) sorted vertices and \(\binom{M+d-1}{d}\) sorted lower
   corners of boxes. Permutation invariance covers every ordering. Within a
   box the extrema of squared norm occur at its lower and upper corners because
   all coordinates are nonnegative. A wholly exterior box therefore has only
   nonpositive corners. A strictly interior box needs no check.
3. For every other box, including tangency at its upper corner, enumerate all
   \(2^d\) corners, sorting each vertex separately for lookup. Storage of
   \(|E|\le Dd(2M-1)\) suffices: increasing a single grid index by one adds
   at most \(2M-1\) to the sum of squares. Choose
   \[
     q=\max\bigl(\{0\}\cup\{V(j)/E(j): E(j)>0\}\bigr)
   \]
   over that box's corners. The code compares fractions by cross multiplication
   and checks \(V(j)\le qE(j)\) at **every** corner, including zero denominators.
   This is precisely \(F(v)\le\lambda(s-\|v\|^2)\) with the same
   \(\lambda=qM^2/(d! A^d)\ge0\) throughout that box.

For any point \(t\) of a box let \(p_v\) be the product interpolation weights
of its corners. They are nonnegative, sum to one and give \(t=\sum p_vv\).
Separate affinity gives \(F(t)=\sum p_v F(v)\). On a boundary box,

\[
 F(t)\le\lambda\left(s-\sum p_v\|v\|^2\right)
       \le\lambda(s-\|t\|^2),
\]

since \(\sum p_v\|v\|^2-\|t\|^2=\sum p_v\|v-t\|^2\ge0\).
On a wholly exterior box interpolate the corner signs directly. This proves
the continuous assertion, also on shared faces and on the sphere itself.

## The cardinality inequality

Suppose all distinct points \(z_i\) on the period-two torus have wrapped
squared separations at least \(s\). The all-ones quadratic form for \(F-1\)
and the exterior inequality give

\[
 N^2\le\sum_{i,j}F(z_i-z_j)\le N F(0).
\]

Thus a row with \(F(0)<N\) proves that some pair has wrapped squared
separation **strictly less** than \(s\). No restriction to rational centers
or to a finite subgroup of the torus was made.

## Witness results

All entries below are exact. The last column counts boundary boxes after
permutation reduction. The coefficients and integer mesh samples in
`certificate.json` are the numerical part of the proof.

| N | M | 10000 s | 10000 F(0) | boundary boxes |
|---:|---:|---:|---:|---:|
| 21 | 16 | 17800 | 207603 | 2529 |
| 22 | 16 | 17563 | 214402 | 2531 |
| 23 | 16 | 17250 | 228764 | 2532 |
| 24 | 16 | 16990 | 239682 | 2524 |
| 25 | 22 | 16710 | 249763 | 7985 |
| 26 | 32 | 16450 | 259935 | 32095 |

## Conclusion

Combining the strict separation conclusion with the geometric inequality
gives \(8/(L^2b^2)<s\). Consequently

\[
 \frac{\delta}{\delta_5}<2N b^5(s/8)^{5/2}.
\]

For each row the verifier compares the rational number
\(4N^2 b^{10}(s/8)^5\) with \((998/1000)^2\) at \(b=1\) and with
\((9997/10000)^2\) at \(b=2501/2500\). The largest bound in each case occurs
at 24. Even there the strict upper ratios are below \(997700/10^6\) and
\(999697/10^6\), respectively. The displayed millionths in the replay are
obtained by integer square root rounded strictly upward; the comparisons use
the fractions themselves.
