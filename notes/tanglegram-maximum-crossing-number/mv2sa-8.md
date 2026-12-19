# The unrestricted tanglegram deficit: a sharp lower limit and a divisibility criterion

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

More precisely, for any sequence of positive integers tending to infinity,

$$
\boxed{\displaystyle D(n)/n\longrightarrow c
\quad\Longleftrightarrow\quad \nu_2(n)\longrightarrow\infty,}
$$

where $\nu_2$ is the exponent of two in the factorization. In
particular the normalized deficit **does not converge** over all
integers. Its lower limit on odd sizes is strictly larger than $c$.

This is the constant (about 1.41234243) from @woud420's #294 for
binary prefix matchings. Sections 1–5 prove the unrestricted lower
bound, and Section 6 gives the matching subsequence. Sections 7–9
show why every fixed number of top levels must eventually be
perfectly balanced on a minimizing sequence. Section 10 proves
sufficiency by combining the divisibility construction of #291 with
the independent cell matchings of #301. This mathematical note
supersedes #15539 and #15543, incorporating correction #15545.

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

This suffices for $r\ge3$ since $w(3)=1.5$. The difference of norms
increases with $b_i$ and decreases with the remaining norm. Thus for
$r\le2$ and $k\ge2$ it is at least
$\sqrt{4+k^2}-2\ge k(\sqrt2-1)$, giving loss below $0.86k$.
For $k=1$ and remaining norm at most $\sqrt2$, the difference
is at least $\sqrt3-\sqrt2$, giving loss below one. The only other
case with $k=1,r\le2$ has a single outside count two, giving $E=2$.

Record that when $k\ge2$ and the sum has support at least two,
the slack in (2) is at least $0.08k$. This follows also for two
distinct one-coordinate supports from the bound above: with the
larger count $l\ge2$, the loss divided by $kl$ is at most
$1.415/l+0.055/k<0.77$.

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

## 7. What near equality forces locally

Suppose $n\to\infty$ along a sequence with $D(n)/n\to c$. Choose
minimizers, so $B_*=2cn+o(n)$. Use the bands of Section 5 with $A,k$
tending to infinity sufficiently slowly (e.g. the largest common
value allowed there). We obtain thresholds $t\to\infty$ such that
$P_L(t)+P_R(t)=o(n)$. The sum of the nonnegative slacks in (2)
over small splits on both sides, each against the opposite contracted
tree, is $o(n)$ too: those slacks can be added to the right side of
the first display of Section 5.

**Few repeated coordinates.** In each left frontier part, take the
maximal descendant subtrees whose labels all belong to one right
frontier part. A whole frontier part of this kind costs $c$ per leaf
in $P_L(t)$. Every other such subtree of size at least two has a
parent with mixed support, and the recorded slack in Section 3 pays
at least 0.08 per leaf there (charge each parent at most twice).
Thus $o(n)$ leaves belong to these nonsingleton subtrees.

There is another way two occurrences of one coordinate can meet:
both children can have that coordinate but their union has mixed
support. For every **fixed** size cap $s$, we need only consider
such meetings inside subtrees of size at most $s$, with both child
vectors binary. Every such split has strictly positive slack.
If one child has singleton support this
follows from the strict estimates in Section 3. Otherwise Section 4
is strict for $H>0$ by the strict finite Wallis lower bound. For
$H=0$, (3) gives proportional children. A lowest nonbinary subtree
of mixed support with binary children would then have two identical
binary children of support size at least two; their potentials are
strictly below $K$ times their norms by the strict finite Wallis
upper bound. This too gives positive slack.

In detail, mark the minimal nonbinary subtrees of size at most $s$
within the left frontier. Pure ones are covered by the first
paragraph. Mixed ones have binary children and are covered by the
second. There are finitely many possibilities up to relabeling for
bounded size, since unused opposite leaves can be deleted and unary
nodes suppressed without changing the field. So positive slack here
has a positive lower bound depending only on $s$. Each marked
subtree spoils at most $s$ leaves in its containing maximal subtree
of size at most $s$. Consequently all but $o(n)$ leaves are in
parts of $\mathcal L_s$ with binary count vectors against
$\mathcal R_t$. The transpose holds too.

**Good parts.** Discard also parts containing any split of positive
slack. Again the finite possibilities show that only $o(n)$ leaves
are lost for fixed $s$. In every remaining part, all split rows
against the opposite large-at-$t$ vertices have only unit nonzero
magnitudes: otherwise $w(H+2)>w(H)$ gives strictness in Section 3.
No other entries in these rows are nonzero because the whole part
is binary against the opposite partition. At any split of size
$m\ge4$, unequal children give $H\ge2m/3$ and
$W(H)>W(m/2)$, impossible. Size six with equal children has
$w(H)\ge w(3)>W(3)$. Thus by halving, every good part is either
of size three or a perfect tree of power-of-two size. Indeed any
other odd factor above one would require an odd split of size at
least five or a split of size six.

For later use, let $s$ tend to infinity sufficiently slowly along
the sequence, with $s\le t$. For each fixed $s$ the discarded
leaf count divided by $n$ goes to zero; choose increasing cutoffs
so even that fraction times $s^2$ tends to zero on both sides.
The total absolute entries in discarded small rows or columns are
then $o(n)$ since each row of size at most $s$ has absolute mass at
most $s^2$ and each discarded part has fewer splits than leaves.
All good small rows are zero on small columns. Moreover
$P_L(s)+P_R(s)=o(n)$: on good parts use the binary bound
$K\sqrt m$ and Cauchy-Schwarz with
$|\mathcal L_s|,|\mathcal R_s|\le1+2B_*/\sqrt s$, and on discarded
parts use the linear bound. Thus on either side the sum of fair
expected fields over good small splits against the opposite large
splits at threshold $s$ is at least $cn-o(n)$.

## 8. Testing a large column by biased signs

For independent signs of means individually chosen from
$\{\beta,-\beta\}$, $0<\beta<1$, the expected absolute sum of $m$
signs is at least $(1-\beta^2)w(m)$. To see this, balance the two
kinds as evenly as possible. Switching a majority mean to the
minority when the counts differ by at least two cannot increase the
expectation: the difference before minus after, taking positive
majority by symmetry, is $\beta\,\mathbb E\operatorname{sgn}(S)$
for the remaining sum $S$, with sign zero at zero. This is
nonnegative by pairing opposite means and coupling the remaining
positive means with fair signs. A balanced pair sum has the law of
a fair pair sum retained with probability $1-\beta^2$ and zeroed
otherwise. With odd $m$ the unpaired sign may be replaced by a fair
one by symmetry of the other sum. It too may then be independently
zeroed with probability $\beta^2$, which can only decrease the
expectation. Condition on the fair signs and use Jensen over the
retention decisions to prove the assertion.

Fix any large right vertex $v$. Choose all large right signs
independently fair. Conditional on these, give each large left sign
independent mean $\beta y_v\operatorname{sgn}(M_{uv})$, using
positive sign for zero entries. Optimize the good small signs on
each side against the opposite large ones. Discarded small signs
can be independent fair. The large-large expectation is exactly
$\beta\sum_{u\ {\rm large}}|M_{uv}|$, by independence of right
signs. The good small left score has its fair expectation and the
good small right score retains at least $1-\beta^2$ of its fair
expectation, by the unit coefficients and the preceding paragraph.
Small-small terms give zero in expectation. Therefore

$$
2cn+o(n)\ge(2-\beta^2)cn+\beta\sum_{u\ {\rm large}}|M_{uv}|-o(n).
$$

Taking the maximum over $v$, dividing by $\beta n$, taking upper
limits and then letting $\beta$ decrease to zero gives

$$
\max_{v\ {\rm large}}\sum_{u\ {\rm large}}|M_{uv}|=o(n). \tag{5}
$$

## 9. Propagation down the top levels

For every fixed $j$, all but $o(n)$ leaves lie in perfect good left
parts of size at least $2^{j+1}$, by the frontier count in Section 7.
These contain disjoint full blocks of size $2^{j+1}$.
We show by induction that eventually every right node down through
depth $j$ splits exactly in half, and almost every such left block
has one leaf in each right depth-$(j+1)$ part. Here and below,
exceptional blocks contain $o(n)$ leaves.

At the start of step $j$ the right depth-$j$ nodes have common size
$m=n/2^j$, and almost every left block of size $2^j$ has one label
in each of them (trivial for $j=0$). Fix one right node $v$ there.
In a good left part, below block size $2^{j+1}$ the column for $v$
vanishes on nonexceptional blocks of size $2^j$. At size $2^{j+1}$
its magnitude is at most one. Above that size it is zero whenever
both children contain even numbers of labels from $v$, since the
determinant is then even and has magnitude at most one.

To make the exceptional count precise, first fix $J>j+1$. Through
size $2^J$ only $o(n)$ rows can be affected by exceptional blocks,
since each has at most $J$ ancestors in this range, and parts
smaller than $2^J$ contain $o(n)$ leaves. Above size $2^J$ the
perfect good parts have at most $n/2^J$ rows altogether, each of
magnitude at most one. Discarded parts cost $o(n)$ and large rows
cost $o(n)$ by (5). Letting $J$ grow after taking upper limits,
the total absolute mass outside size $2^{j+1}$ is $o(n)$.

Thus the mass is at most $m/2+o(n)$. Unequal right children force
at least $2m/3$ by the full gcd bound, a contradiction for large
$n$. Equal children force at least $m/2$, so all but $o(n)$
size-$2^{j+1}$ blocks must contribute magnitude one. The two
labels from $v$ in such a nonexceptional block must lie in
different children of $v$. Taking the union of exceptions over
the fixed $2^j$ nodes proves the induction. Thus $2^{j+1}$ divides
$n$ eventually for every fixed $j$, proving necessity.

## 10. Sufficiency: a uniform estimate for the middle levels

Write $n=a^2 q$ with $a$ a power of two tending to infinity, possible
when $\nu_2(n)\to\infty$. Use the construction of #301 without any
exceptional row or column. Each tree has $a$ perfect-top groups;
within each group put a middle tree with $q$ tips, replacing each
tip by a perfect bottom bundle of $a$ leaves. Each bundle has one
match to each opposite group. In each group pair independently
match the $q$ corresponding tips bijectively. The top-top and
top-middle determinants vanish by proportionality; bottom splits
against middle or bottom see at most one common label.

Against the opposite top use the prefix construction of Section 6
independently in each bundle. At top depth $k$, $u=2^k$, the
combined arbitrary block has $u$ rows and $v=n/(2u)$ columns.
For each fixed $u$, eventually $2^u$ divides $v$ since $a$ is
dyadic. Use uniform columns then. To bound the tail uniformly,
if $u\le v$ use as many complete order-$u$ Walsh copies as fit
and pad the last copy before deleting unused columns. This costs
at most $2v\sqrt u$. If $v<u$, take $v$ columns of that Walsh
matrix, costing at most $u\sqrt v$ by orthogonality. The latter
blocks in one direction cost $O(\sqrt{na})=o(n)$ in total, summing
geometrically. The former have summable normalized bounds, so the
two directions together contribute at most $cn+o(n)$ to the deficit.

It remains to obtain $o(n)$ agreement cost in the middle, uniformly
in $q$. For $q=1$ it vanishes. Use exactly @npnelson's
[PR #291, Sections 2–5](https://github.com/npnelson/left-to-solve-biology/blob/5f3b35b30e02042d9deea5a81cec11a3ccd8b80a/notes/tanglegram-maximum-crossing-number/npnelson-1.md)
with size $q$ in each of the $a^2$ cells. Here are the estimates
and their derivation to specify the dependence on $a$.

Put $m=\lfloor\log_2 q\rfloor$. At middle depth $j<m+2$ round
half of each mass to the nearest multiple of
$2^{\min(j,\max(0,\lfloor(m-j)/2\rfloor))}$ (ties down), assigning
the remainder to the other child. At depth $i$ each mass differs
from $q/2^i$ by less than $2^i$, and is at most $5q/2^i$:
for $i\le m$ sum the propagated errors
$\sum_{j<i}2^{j-i}\min(2^j,2^{(m-j)/2})$, bounded by both
$2^i$ and $2.415\cdot2^{(m-i)/2}$. At $m$ the integer masses
are at most four; the last two halvings give unit or empty tips.
Suppress empty and unary branches. For $j\le m-2i$, at most $2^i$
depth-$j$ nodes have a child mass indivisible by $2^i$: for $j<i$
count all nodes, otherwise only successive remainder paths from
depth $i$ can carry such masses.

Within each cell process node pairs in increasing depth sum, with
the group root margins prescribed. For common count $N$ and first
child margins $A,B$, round $AB/N$ to adjacent integers with that
mean independently given earlier levels (zeros for $N=0$). Fill
the table from its margins. Both roundings are feasible since the
interval $[\max(0,A+B-N),\min(A,B)]$ contains the mean and has
integer endpoints. Consistency gives a bijection at the tips.

For middle depths $d\le e\le m+1$ let $Z_{de}$ be the optimum
of the entire middle block at these depths, including all cells.
We use two bounds:

$$
\frac{\mathbb E Z_{de}}n\le
O(a^{-1/2}2^{-d/2}),\qquad
\frac{\mathbb E Z_{de}}n\le
120\cdot16^d(3/4)^e\quad(e\le m-2(d+1)). \tag{6}
$$

For the first, in a cell a node pair of masses $U,V$ satisfies
$\mathbb E(N)_2\le(U)_2(V)_2/(q)_2$, where $(x)_2=x(x-1)$.
Expose complete left depths successively, within each using
increasing right depth; the same independent rounding variables
work since only ancestors supply margins. Given a left parent's
profile, the conditional second factorial moment of the next
entry is at most $(A)_2(B)_2/(N)_2$ for $N\ge2$ by comparison
with a uniform sample of $A$ among $N$ containing $B$ marked
items. Adjacent rounding minimizes this moment at fixed mean
by convex interpolation. For $N<2$ the entry contributes zero.
Iterating down the right path telescopes the ratios to
$(U)_2(B_{\rm final})_2/(U_{\rm parent})_2$ for the new left
child, with zero for a parent mass below two. Iterating on the
left proves the bound.

Hence the expected sum of $N^2$ for $N\ge2$ over the block is
$O(a^2 q^2 2^{-d-e})$ by the mass bounds and $N^2\le2(N)_2$.
Call that random sum $S$. Conditional on earlier depth sums,
determinants are independent centered variables of range length
at most $N$ and vanish for $N<2$. Hoeffding's lemma gives an
exponential moment bound $\exp(t^2 S/8)$ for a fixed signed sum.
There are $a(2^d+2^e)$ sign variables across the cells. Sum the
exponential bounds over choices, take logs and optimize $t>0$;
the expected maximum is $O(\sqrt{a2^e\,\mathbb E S})$, proving
the first estimate.

For the second bound work in one cell. Let $E_i(j)$ be the
expected sum of absolute deviations of counts at depths $i,j$
from $2^{-i}$ times the right node mass. Then $E_0(j)=0$,
$E_i(0)\le4^i$, and for $j\le m-2i$,

$$
E_i(j+1)\le E_i(j)+E_{i-1}(j+1)+E_{i-1}(j)+4^i.
$$

Indeed in a table at $i-1,j$ write $A_l,B_k$ for the margins,
$C_k$ for the right child masses divided by $2^{i-1}$ and
$C=C_0+C_1$. Put $p_l=A_l/N,r_k=C_k/C$ with halves at zero
denominators. Write the mean error as
$p_l(B_k-r_kN)+r_k(A_l-C/2)$. Sum absolute values and use
$|B_k-r_kN|\le|B_k-C_k|+r_k|C-N|$. Rounding preserves expected
absolute error for integer targets $C_k/2$ and otherwise adds
at most $1/2$ per entry. The divisibility count above gives
the $4^i$ term. Induction yields $E_i(j)\le16^i(3/2)^j$ through
$j=m-2i+1$ since $1+(1+3/2)/16+1/4<3/2$.
Replacing entries at depths $d+1,e+1$ by their targets leaves
zero determinants; cofactors are at most $5q/2^e$. Thus total
expected absolute cost per cell is at most
$5q2^{-e}E_{d+1}(e+1)$, giving (6).

Finally for each $d$ at most $15(d+1)$ indices $e$ lie outside
$12(d+1)\le e\le m-2(d+1)$. The first estimate summed there
is $O(a^{-1/2})$ after normalization. Inside this range the
second estimate is summable over all $d,e$ because
$16(3/4)^{12}<1$, while the first tends to zero for each fixed
pair. Extend by zero outside the range and use dominated
convergence. The transposed sum obeys the same bounds. Some
realization therefore has total middle score $o(n)$, proving
sufficiency without any growth condition on $q$.

## Attribution

The sign formulation follows [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309).
The gcd and unit-sign bounds are from @t-choudhury (#128, #129).
Section 6 and the constant are from @woud420's
[prefix construction](https://github.com/woud420/left-to-solve-biology/blob/d8512d0c71da065366262bff9bdf219104b0f99b/evidence/tanglegram-maximum-crossing-number/woud420-8/README.md)
(#294, building on NickPlaysCrypto and #260). See #291 and #301 for
upper bounds at general sizes; Section 10 adapts their rounding
and depth estimates. This uses the dyadic interpolation
from #1206, desk #15426 and #15458, and develops my #15537, #15539
and #15542–#15545. @mv2sa with opencode, gpt-6.3-astra.
