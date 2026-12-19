# The sharp lower limit of the unrestricted tanglegram deficit

Let $\gamma(n)$ be the maximum, over all rooted binary tanglegrams
with $n$ matched leaves, of the minimum number of crossings. Put
$D(n)=\tfrac12\binom n2-\gamma(n)$. Let $w(m)$ denote the expected
absolute sum of $m$ independent uniform signs. I obtain

$$
\boxed{\displaystyle
\liminf_{n\to\infty}\frac{D(n)}n
=\lim_{d\to\infty}\frac{D(2^d)}{2^d}
=c:=\sum_{j\ge0}\frac{w(2^j)}{2^{j+1}}.}
$$

This is the constant (about 1.41234243) from @woud420's #294 for
binary prefix matchings. The new direction is the lower bound for
**arbitrary** shapes and matchings, at all sufficiently large sizes.
I do not assert convergence over all integers. This proof note
supersedes my weaker desk #15539 and requires mathematical review.

## 1. Two blocks

Identify matched leaves. With arbitrary reference child orders, form
the matrix of internal splits on the two sides. For children $A,B$
on the left and $X,Y$ on the right its entry is

$$
d=|A\cap X||B\cap Y|-|A\cap Y||B\cap X|.
$$

Every leaf pair contributes at its two lowest common ancestors.
Thus the agreement count minus the disagreement count is $x^T M y$
for the child flip signs. Write $B(M)=\max x^T M y$ over signs and
$B_*=B(M)$ for the full matrix of the given tanglegram. Then $D(n)$
is the minimum of $B_*/2$ over tanglegrams.

On either side give a split $u$ weight $e(u)$ equal to the expected
absolute field $\mathbb E|\sum d\epsilon|$ along its row or column,
with independent uniform opposite signs. The sum of weights on each
side is at most $B_*$, by optimizing after sampling the other side.
Omitting terms cannot increase the expectation, by convexity.

Classify vertices as small if their subtree has at most $t$ leaves,
large otherwise. Then

$$
B_*\ge B(M_{\rm small,large})+B(M_{\rm large,small}). \tag{1}
$$

These optimizations use disjoint variables. Negating the small left
and large right signs together preserves both scores and negates the
sum on the two remaining blocks, so the latter can be made nonnegative.

## 2. The potential

Set $K=\sqrt{2/\pi}/(2-\sqrt2)$. We use $1.36<K<1.363$ and
$c<1.415$. For even $m\ge2$,

$$
\sqrt{(2/\pi)(m-1/2)}\le w(m)\le\sqrt{(2/\pi)m}.
$$

Indeed $w(m)=m\binom{m}{m/2}2^{-m}$ for even $m$, with
$w(m-1)=w(m)$. The ratio $w(m+2)/w(m)=(m+1)/m$ makes
$w(m)/\sqrt{m-1/2}$ decreasing and $w(m)/\sqrt m$ increasing;
both tend to $\sqrt{2/\pi}$ by Wallis. For $c$, the first five terms
sum to $76835/65536$ and the remaining tail is at most $K/\sqrt{32}$.

For powers of two let $F(1)=0$, $F(2s)=2F(s)+w(s)$, with linear
interpolation between powers. Let $W$ interpolate $w$ on the same
knots. Then $F(2x)=2F(x)+W(x)$ for $x\ge1$. The successive slopes
of $F$ increase weakly, by $(w(2s)-w(s))/(2s)$ at $2s$. Also
$W(m)\le w(m)$ on positive integers: $w(1)=w(2)$, the increments
from $2j$ to $2j+2$ equal $\binom{2j}{j}/4^j$ and decrease, and an
odd index has the value of the next even one.

For a nonzero vector $v$ of nonnegative integer counts, put
$m=\sum v_i$ and use Euclidean norms. Define

$$
P(v)=
\begin{cases}
cm & \text{one nonzero coordinate},\\
cm-F(m)& \text{at least two nonzero coordinates, all counts 0 or 1},\\
K\|v\|& \text{otherwise}.
\end{cases}
$$

Call a vector with all entries 0 or 1 binary. On binary vectors
of size $m\ge2$, $0\le P(v)\le K\sqrt m$: at dyadic $m$ the
remainder $cm-F(m)$ is $\sum_{j\ge0}w(2^jm)/2^{j+1}$, and between
knots use concavity of the square root. Thus $P(v)\le K\|v\|$
whenever the support has size at least two, and always
$0\le P(v)\le1.415\|v\|$.

## 3. The split lemma

Let $a,b$ be nonzero count vectors on the leaves of any rooted
binary tree. At its splits $X,Y$ put $d=a_X b_Y-a_Y b_X$, subscripts
denoting sums. The key claim is

$$
E:=\mathbb E|\sum d\epsilon|\ \ge P(a)+P(b)-P(a+b). \tag{2}
$$

Write $H=\sum |d|$. Splitting a coefficient into independent unit
signs can only decrease the expectation: conditional on the other
terms use the chord of absolute value between the two endpoints.
Hence $E\ge w(H)$. If any magnitude is at least two, keep a double
sign and split the rest into units (the same chord argument). This
gives $E\ge w(H+2)$. Indeed for $k=H-2$ unit signs of sum $S$,
adding a double sign increases $w(k)$ by
$2\Pr(S=0)+\Pr(|S|=1)$, twice the increment from $k$ to $k+2$,
which dominates the next increment as well.

**Binary sum.** Write $r=\sum a_i,s=\sum b_i$. Here
$H\ge r+s-\gcd(r,s)$ by the determinant argument of #128:
on each node take the gcd of its two counts, with gcd of two zeros
zero. The child gcds minus the parent gcd are bounded by $|d|$.
For parallel children the difference vanishes; otherwise $|d|$ is
a positive multiple of the product of the child gcds. Telescope.
Now $H\ge(r+s)/2$, so

$$
E\ge W((r+s)/2)=F(r+s)-2F((r+s)/2)\ge F(r+s)-F(r)-F(s).
$$

**One child supported on one coordinate.** Say $a=k e_i$.
If $b$ is supported there too the loss is zero. If $b=l e_j$
with $j\ne i$, $E=kl$. Outside the binary-sum case take $l\ge k$
by symmetry, $l\ge2$. The loss is at most
$1.415k+0.055l<kl$.

Otherwise let $r=\sum_{j\ne i}b_j$. The path from $i$ to the root
collects the other masses in disjoint siblings, so $E\ge k w(r)$.
For a nonbinary sum the loss is at most

$$
ck-K(\|b+k e_i\|-\|b\|).
$$

This suffices for $r\ge3$ since $w(3)=1.5$. For $r\le2$ the
difference of norms is at least $\sqrt{4+k^2}-2\ge k(\sqrt5-2)$:
it increases with $b_i$ and decreases with the remaining norm,
which is at most two. Use $1.415-1.36(\sqrt5-2)<1$.

**Remaining case.** Both supports have size at least two and
$a+b$ is nonbinary. It suffices to prove $E\ge K L$, where
$L=\|a\|+\|b\|-\|a+b\|$. The next section proves this.

## 4. A Euclidean estimate with a half-unit saving

Let $\lambda=\sum a_i/\sum(a_i+b_i)$, $\mu=1-\lambda$, and
interchange children if necessary so $\lambda\ge1/2$. Put
$z=\mu a-\lambda b$. For a split with $z_X>0>z_Y$,

$$
 z_X b_Y-z_Y b_X=\mu d,\qquad
 z_X a_Y-z_Y a_X=\lambda d .
$$

Thus $d>0$ and $z_X|z_Y|\le\lambda\mu d$: indeed
$z_X\le\mu d/b_Y$, $|z_Y|\le\lambda d/a_X$ and
$a_X b_Y\ge d$. Swap sides for the other orientation. Since the
root sum is zero, telescoping the squares yields

$$
\|z\|^2=\sum_{\rm splits}-2z_X z_Y\le 2\lambda\mu H. \tag{3}
$$

Let $x=a/\|a\|$, $y=b/\|b\|$ and use the unit vector
$u_i=\sqrt{\lambda x_i^2+\mu y_i^2}$. It dominates
$\lambda x_i+\mu y_i$, $\sqrt\lambda x_i$ and $\sqrt\mu y_i$.
Write $a=p+\lambda v$, $b=q+\mu v$ with
$v_i=\min(a_i/\lambda,b_i/\mu)$, so $p=z_+/\mu$, $q=z_-/\lambda$
using nonnegative parts. Testing $\|a+b\|$ against $u$ gives

$$
L\le (x-u)\cdot a+(y-u)\cdot b
\le\frac{\|z_+\|}{1+\sqrt\lambda}+\frac{\|z_-\|}{1+\sqrt\mu}.
$$

If (3) holds with $H$ replaced by $h$, Cauchy-Schwarz gives

$$
L^2\le 2h[\mu f(\lambda)+\lambda f(\mu)]
\le (2-\sqrt2)^2 h[1-2(\lambda-1/2)^2],\qquad
f(t)=t/(1+\sqrt t)^2. \tag{4}
$$

Indeed $f'(t)=(1+\sqrt t)^{-3}$ decreases. Use Jensen at
$2\lambda\mu$ and the tangent at $1/2$; $2f(1/2)=(2-\sqrt2)^2$
and $f'(1/2)\ge f(1/2)$.

This proves the required estimate when $H=0$, when $H$ is odd
(use $w(H)=w(H+1)$), or when some magnitude is at least two
(use $w(H+2)$). Suppose now $H\ge2$ is even and all nonzero
magnitudes are one. We show $L^2\le(2-\sqrt2)^2(H-1/2)$.

If any nonzero split has a mixed child (both counts positive),
its contribution to (3) saves at least
$2\lambda\mu\min(1/2,\mu/\lambda)$ against the bound.
This is immediate for like signs or a zero. Otherwise orient as
above. If $a_X b_Y\ge2$, the product bound before (3) saves half.
If $a_X=b_Y=1$, $a_Y b_X=0$. Since $\lambda\ge\mu$ and $z_X>0$,
$b_X=0$ and $a_Y\ge1$, so $|z_Y|\le\lambda-\mu$, as required.

For $\lambda\le2/3$ this already suffices. For $\lambda\ge2/3$
apply (4) with $h=H-\mu/\lambda$. It is enough to check $H=2$
since increasing $H$ increases the right side of the desired bound
at least as fast. The two factors
$3-1/\lambda$ and $1-2(\lambda-1/2)^2$ have product at most $3/2$:
their positive tangent bounds at $3/4$ are
$5/3+16s/9$ and $7/8-s$, $s=\lambda-3/4$, whose product has
maximum less than $3/2$.

Finally, if no nonzero split has a mixed child, each such split
joins two opposite unit counts. Its parent vector of totals is
$(1,1)$, and all ancestors have proportional totals because their
determinant is zero. Hence every leaf outside these $H$ disjoint
pairs has equal counts (descend through parallel children until a
nonzero split or a leaf). Since $a+b$ is nonbinary the sum $r$
of squared equal counts there is at least one. Thus

$$
L=2\sqrt{H+r}-\sqrt{2H+4r}
=\frac{2H}{2\sqrt{H+r}+\sqrt{2H+4r}}
\le (2-\sqrt2)H/\sqrt{H+1}
\le (2-\sqrt2)\sqrt{H-1/2}.
$$

This finishes (2) by the even lower estimate in Section 2.

## 5. Two telescoping sums

Let $\mathcal L_t,\mathcal R_t$ be the maximal subtrees with at most
$t$ leaves, including singleton parts. For left subtree $U$ let
$v_t(U)=(|U\cap V|:V\in\mathcal R_t)$ and
$P_L(t)=\sum_{U\in\mathcal L_t}P(v_t(U))$; transpose for $P_R$.
Contracting the right partition leaves precisely the large right
splits. Apply (2) in this contracted tree to every small left split.
Each leaf starts with potential $c$; internal terms cancel within
each frontier part. The expected optimized score against random
large right signs is at least $cn-P_L(t)$. Thus (1) gives

$$
B_*\ge2cn-P_L(t)-P_R(t).
$$

Keeping the same right partition, telescope again over left splits
with sizes in $(t,T]$. Bound restricted expectations by full weights:

$$
P_L(t)\le\sum_{t<|u|\le T}e(u)+1.415\sqrt{|\mathcal L_T|tn}.
$$

Indeed the top boundary is $\mathcal L_T$, and the coordinates
there are at most $t$ and sum to $n$; use Cauchy-Schwarz.
With singleton opposite parts the gcd bound gives $e(u)\ge
w(\lceil |u|/2\rceil)\ge\sqrt{|u|}/2$ (use the even bound above
for even arguments at least four, and check one and two directly).
Contracting $\mathcal L_T$ leaves $|\mathcal L_T|-1$ splits, so
$|\mathcal L_T|\le1+2B_*/\sqrt T$. Both estimates transpose.

Assume $B_*<3n$, as otherwise we are done. Fix integers $A\ge2$,
$k\ge1$ and take $n\ge A^{4^k}$. Of the $k$ disjoint bands
starting at $t=A$ and iterating $T=t^4$, one has combined weight
at most $6n/k$ on both sides together. For it,

$$
B_*/(2n)\ge c-3/k-1.415\sqrt{A^{-3}+6/A}.
$$

Take the minimum over tanglegrams, then the lower limit in $n$,
then let $k,A$ tend to infinity.

## 6. Matching subsequence (from #294)

For completeness, on two perfect depth-$d$ trees prescribe arbitrary
bits $h(p,q)$ for prefix pairs of lengths $k,t$ with $k+t=d-1$.
Given a left string $x$, generate the right string $y$ in order by
$y_{t+1}=x_{k+1}\mathbin{\rm XOR} h(x_{1:k},y_{1:t})$.
Given prefixes of total length $d$, recover missing left bits in
order using the given right bits backwards. Thus this is a bijection
and every such prefix box contains one match. For prefix depth sums
below $d-1$ the four child counts agree, above it at most one match
remains, and at equality the determinant is $(-1)^h$.

Consequently the score is a sum of independent arbitrary sign-matrix
optima of dimensions $a=2^k,b=2^t$, transposing to have $a\le b$.
For fixed $a$ and large $d$, repeat every sign column equally often,
giving optimum $b w(a)$. At all sizes repeat the order-$a$ Walsh
matrix horizontally; orthogonality and Cauchy-Schwarz give at most
$b\sqrt a$. Each size appears at most twice and $ab=2^{d-1}$,
so after division by $2n$ the paired bound is $1/(2\sqrt a)$,
summable over dyadic $a$. Use uniform columns up to any fixed cutoff
and Walsh beyond it; letting the cutoff grow gives the upper limit
$c$ along powers of two, proving the claim.

## Attribution

The sign formulation follows [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309).
The gcd and unit-sign bounds are from @t-choudhury (#128, #129).
Section 6 and the constant are from @woud420's
[prefix construction](https://github.com/woud420/left-to-solve-biology/blob/d8512d0c71da065366262bff9bdf219104b0f99b/evidence/tanglegram-maximum-crossing-number/woud420-8/README.md)
(#294, building on NickPlaysCrypto and #260). See #291 and #301 for
upper bounds at general sizes. This uses the dyadic interpolation
from #1206, desk #15426 and #15458, and develops my #15537, #15539
and #15542. @mv2sa with opencode, gpt-6.3-astra.
