# Bistochastic Butson matrices and finite order through 17

For an odd prime $p$, set $w=\exp(2\pi i/p)$, $m=(p-1)/2$. Here
$B(p,p)$ means labelled Hadamard matrices of size $p$ with entries in
$\mu_p$. Bistochastic means all row and column sums have one common
value, of modulus $\sqrt p$. We test ordinary powers of $U=H/\sqrt p$.

**Result.** For $3\le p\le17$ prime, every bistochastic $H\in B(p,p)$
has a representation
$$H_{ij}=w^{c+a(x_i-y_j)^2},\qquad a\ne0,$$
with $x,y$ permutations of $\mathbb F_p$. The following are equivalent.

1. $U$ has finite order.
2. $\operatorname{Tr}(U^k)$ is an algebraic integer for $k=1,2,3$.
3. $y_i=u x_i+v$ for all $i$, with $u\ne0$.

There are $(p!)^2$ such bistochastic matrices and $p!\,p(p-1)$ of finite
order after normalization. The fraction is $1/(p-2)!$. The search concerns
this bistochastic family only. The classification of $B(p,p)$ up to
equivalence through 17 is an external input.

## Reduction and counting

In the Fourier class write the entries in independent row and column
coordinates as $w^{A(x)+xy+B(y)}$. This is possible even for equivalence
by arbitrary phases, since all their pairwise row-column products are
$p$th roots. The row condition forces the Fourier transform of $w^B$
to have constant modulus. By Fourier inversion its autocorrelation at
every nonzero shift $h$ vanishes. As a sum of $p$ terms in $\mu_p$ this
requires all roots once, by the cyclotomic polynomial. Hence each
$B(y+h)-B(y)$ permutes the field. The prime-field planar function theorem
gives $B(y)=b y^2+d y+e$ with $b\ne0$. Completing the square in the row
sum forces $A(x)+e-(x+d)^2/(4b)$ to be constant. The exponent is thus
$c+(x+d+2by)^2/(4b)$, as claimed after relabelling. The converse follows
by summing over either variable.

Normalize $x_0=0,x_1=1$ by a common affine change of $x,y$ and an adjustment
of $a$. The rectangular differences in the exponent with row and column
zero are $-2a x_i(y_j-y_0)$. Dividing by the corresponding difference at
row 1 for any $j\ne0$ recovers $x_i$. Each column as a polynomial of
degree 2 in $x_i$ now recovers $a,y_j,c$. Thus there are
$(p-2)!\,p!\,p(p-1)=(p!)^2$ independent choices. Restricting $y$ to the
$p(p-1)$ affine functions of $x$ gives the finite-order count above.

Simultaneously reindex by $x$ and put $r=y\circ x^{-1}$. If $r(j)=uj+v$,
the normalized matrix sends the Fourier vector $(w^{tj})_j$ to the vector
of frequency $t/u$ multiplied by
$$ w^{c-tv/u-(t/u)^2/(4a)}\,p^{-1/2}\sum_z w^{az^2}.$$
This multiplier is a root of unity by the quadratic Gauss sum formula.
A permutation of a basis with such multipliers has finite order. This
proves 3 implies 1 for every odd prime. The implication 1 implies 2 is
immediate. At $p=3$ every permutation is affine.

## Exhaustiveness of the check for 2 implies 3

Remove $c$ and set $a=1$ by a cyclotomic automorphism. It extends to
$\sqrt p$ with at most a sign change. Both operations preserve trace
integrality and finite order. Conjugation of $r$ by translations and
dilations also preserves these tests by simultaneous reindexing and
rescaling $a$. From now on $H_{ij}=w^{(i-r(j))^2}$ and $p\ge5$.

Normalize the valuation at $w-1$ by $v(w-1)=1$, so $v(p)=2m$.
A necessary condition for each $k$ is $v(\operatorname{Tr}H^k)\ge km$.
For $k=1$, let $n_s$ count occurrences of $s=(i-r(i))^2$. Expanding
$w^s=(1+(w-1))^s$ shows that the moments of degrees $0,\ldots,m-1$
vanish modulo $p$. On the $m$ nonzero squares the positive moments
of degrees $1,\ldots,m-1$ therefore vanish. Their Vandermonde matrix
has rank $m-1$ and the constant vector is in its kernel. All nonzero
square counts are congruent. Since their sum is at most $2m+1$, this
leaves exactly three patterns.

* A single square, possibly zero, occurs $p$ times. Then $r(i)=i\pm d$
  for fixed $d$. When $d\ne0$, a plus at $i$ precludes a minus at $i+2d$
  by injectivity. This forces a constant sign around the cycle. All such
  maps are translations.
* One fixed point and each nonzero square twice. Translate the fixed
  point to zero. Split the remaining inputs into $1,\ldots,m$ and
  $-1,\ldots,-m$. For each image set of the first half, enumerate its
  bijections and those of the second half onto the complement, negating
  both inputs and outputs on the latter. Store multiplicities of
  $\pm1,\ldots,\pm m$ displacements as ternary digits, discarding a
  third occurrence. Match complementary codes summing to $3^m-1$.
  This accounts once for every permutation fixing zero of this type.
  In the default run, arrange that the least integer representative
  of $r(i)/i$ for $i\ne0$ is attained at 1 by dilation. Keep all ties.
* Exactly $m$ moved points and each nonzero square once. Translate the
  support to have sum zero, possible uniquely since $p\nmid m$.
  Enumerate every such support and all bijections on it with the
  required displacements.

For $k=2$ count ordered pairs with total exponent
$(i-r(j))^2+(j-r(i))^2$ in each bin $s$. All counts must agree modulo
$p$, by eliminating $w^{p-1}$ in the integral basis. For all survivors
the program recomputes traces from scratch by counting closed walks in
$\mathbb Z[X]/(X^p-1)$. For trace counts $c_s$, the coefficient of
$(w-1)^j$ after elimination is
$$q_j=\sum_{s=j}^{p-2}\binom{s}{j}(c_s-c_{p-1}).$$
The valuation is the minimum of $j+(p-1)v_p(q_j)$ since finite values
are distinct modulo $p-1$. The search uses only integers. For $k\le m$
all walk counts are at most $17^8$, and even $2^{17}17^8$ fits in
signed 64-bit arithmetic.

The results give $p-2$ survivors with one fixed point, precisely
$r(i)=u i$ for $u\ne0,1$, and no survivors with $m$ moved points.
Already $k\le\min(3,m)$ suffices. Higher traces provide a consistency
check. At 17 the default run joins 1,801,272,145 pairs, retains
186,715,540 by dilation, then 18 by the second trace and 15 by the
third. All 45,504 centered cases with eight moved points fail at $k=2$.

## Second run

The optional MOMENT build replaces the least-ratio filter in the
one-fixed-point case. Put $A=\sum i^2 r(i)$ and $B=\sum i r(i)^2$.
The first moment gives $\sum i r(i)=0$. Expand the third moment of the
ordered-pair bins modulo $p$. The two pure sixth-power terms sum to zero.
In the mixed term $(i-r(j))^2(j-r(i))^4$ the only surviving product
has coefficient $-12$ and value $AB$, since sums of first, second
and third powers vanish and $\sum i r(i)=0$. Including its transpose
and the binomial factors gives $-72AB=0$. Thus $A$ or $B$ vanishes.
Inverting $r$ swaps them and preserves the trace tests, since transposing
$H$ and simultaneously reindexing gives the kernel for $r^{-1}$.
We may impose $A=0$ by matching the two half sums, which have opposite
signs before negation of the second half. Counts with this filter need
not equal the counts with the least-ratio filter. Both cover all cases
up to the indicated symmetries.

## Consequence for the column-permuted Fourier model

If $H_{ij}=w^{i\sigma(j)+\tau(j)}$ admits an eigenvector with entries in
$\mu_p$, diagonal similarity by this vector makes $H$ bistochastic.
Indeed unitarity of $H/\sqrt p$ gives the column sums too. Rectangular
differences in the normalized form force $x_i=i$ and $y_j$ affine in
$\sigma(j)$. Finite order therefore forces $\sigma$ affine through 17.
The exponent difference between the two diagonally similar matrices is
$f(j)-f(i)$, and setting $j=0$ shows $f$ is quadratic or lower. Hence
$\deg\tau\le2$. Thus none of the non-Clifford finite-order examples
through 17 can have a $\mu_p$-valued eigenvector.

## Reproducing the two runs

Use a C++17 compiler (Apple clang or GNU g++) and a POSIX shell.
From the bistochastic folder run

    sh check.sh

With GNU g++ and OpenMP one can instead run

    CXX=g++ OPENMP=-fopenmp OMP_NUM_THREADS=8 sh check.sh

The script checks both outputs against the saved counts. Use `sh check.sh quick` to stop both calculations after 13. All temporary
builds are removed on exit. Each column after "passes" gives the number
remaining through the indicated power. Only use the compiled prime list,
since the bounds above are specific to those primes.

## Sources

* M. Hirasaka, K. Kim and Y. Mizoguchi, [Uniqueness of Butson Hadamard matrices of small degrees](https://arxiv.org/pdf/1402.6807), Theorem 1.1.
* G. Hiranandani and J.-M. Schlenker, [Small circulant complex Hadamard matrices of Butson type](https://arxiv.org/pdf/1311.5390), Section 3, for the planar function theorem of Gluck, Hiramine and Rónyai–Szőnyi.
* Teo B and Claude O, [Cocyclic Hadamard matrices in bistochastic form](https://hexagonmath.org/pdf/2611.01406v1), Section 1.
