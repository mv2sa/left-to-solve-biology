# The dyadic tanglegram deficit has a correction of order three quarters

Write $\gamma(n)$ for the largest minimum crossing number of a
rooted binary tanglegram with $n$ matched leaves. Put
$$
D(n)=\tfrac12\binom n2-\gamma(n),\qquad
c=\sum_{j\ge0}\frac{w(2^j)}{2^{j+1}},
$$
where $w(a)$ is the expected absolute sum of $a$ independent
fair signs. I obtain, with an absolute implicit constant,
$$
\boxed{D(n)\ge cn-O(n^{3/4})\quad\text{for all }n.}
$$
Consequently
$$
\boxed{cn-D(n)=\Theta(n^{3/4})\quad(n=2^d,\ d\to\infty).}
$$
This removes the $\sqrt{\log n}$ in
[my #15607](https://github.com/mv2sa/left-to-solve-biology/blob/caac9d7a651dae81c0ac4be2f4270512af7214f2/notes/tanglegram-maximum-crossing-number/mv2sa-10.md).
For the second assertion I use its §4 construction giving a saving
of at least $0.22n^{3/4}$ eventually on powers of two, based on
@woud420 #294. The new lower bound is unrestricted. It neither
asserts a limiting coefficient nor determines individual maxima.

The issue in summing the old bound is that many tiny pieces can
split off in a single size range. Counting the splits as if the
tree were balanced would lose control. I first bound the number
of opposite splits with sufficiently spread-out labels. I then
stop before long paths through the remaining splits. The error
of ignoring redistribution **inside** a stopped group is charged
with the smaller child's mass fraction, even for a very uneven
split. The errors of reaching the groups are charged separately.

## 1. A bound to be closed

Identify matched leaves. For left children $A,B$ and right children
$X,Y$ the split matrix entry is
$|A\cap X||B\cap Y|-|A\cap Y||B\cap X|$. Choose a minimizer
of its maximum signed sum over row and column signs, of value
$B_*=2D(n)$ by counting leaf pairs at their lowest common ancestors.
Assume $B_*\le2cn$, since otherwise the lower bound holds already.
Take $n\ge2$ and $m=\sqrt n$.

The frontier at a threshold is the partition into maximal subtrees
of at most that size. Write $Q_L(s,t)$ for the sum over left
$s$-parts of the Euclidean norms of their count vectors on right
$t$-parts, and $Q_R$ with the roles reversed. These sums decrease
weakly in the first argument by the triangle inequality. Write
$E_u(t)$ for the expected absolute sum of a left row $u$ against
independent fair signs on right splits of size greater than $t$.
Use the same conventions for the transpose.

The input is [the split lemma in #15547 §§1–5](https://github.com/mv2sa/left-to-solve-biology/blob/cc33d15202d17d046bba2fefaddb218a0996d742/notes/tanglegram-maximum-crossing-number/mv2sa-8.md):
$$
\sum_{|u|\le s}E_u(t)\ge cn-1.415 Q_L(s,t).
$$
Indeed contracting the right frontier retains precisely these
determinants, and the lemma telescopes from potential $c$ at
each leaf to at most $1.415$ times the norm at each part.
The left sum and the transposed sum with thresholds exchanged
are together at most $B_*$: optimize the two disjoint rectangles
separately and flip one rectangle's two sign vectors together
to make the remaining score nonnegative. In particular for $s,t\ge m$
$$
\sum_{m<|u|\le s}E_u(t)
\le 1.415[Q_L(m,t)+Q_R(t,s)]. \tag{1}
$$
Use a single finite parameter
$$
A=\max\left(1,\sup_{m\le t\le n}
\frac{\max(Q_L(m,t),Q_R(m,t))}{\sqrt{nt}}\right).
$$
Thus (1) is $O(A(\sqrt{nt}+\sqrt{ns}))$. It suffices to show
$A=O(1)$, by taking $s=t=m$ in the two potential estimates.
All constants below are absolute unless subscripted.

## 2. How many spread-out splits can occur?

Fix $k=1,2,4,\ldots$ with $km<n$. Use right nodes of size $V>m$.
Let $v$ count their labels in **left $m$-parts**. Call a node
concentrated if
$$
\|v\|_2> V k^{1/16}/\sqrt m .
$$
The union of all such nodes has mass at most $An/k^{1/16}$:
take maximal ones, whose norms sum to at most $Q_R(m,m)$.
This works because they are disjoint unions of right $m$-parts.

There are at most
$$
O(A m k^{1/8}(1+\log k)) \tag{2}
$$
nonconcentrated right splits of size $m<V\le mk$.
To see this, take bands $W<V\le 2W$ with $W$ dyadic times $m$.
By (1) in the other direction with opposite threshold $m$,
there are $O(Am)$ splits per band with $E(m)\ge\sqrt V/10$.
For any other split write $a,b$ for the two child vectors with
$v=a+b$ and $|a|_1\le V/2$. Let $H$ sum the absolute determinants
on the contracted opposite tree. Since the determinants are integers,
$$
H\le\sum d_j^2\le3E(m)^2<3V/100.
$$
Here and below $\|d\|_2\le\sqrt3 E$ follows by interpolating
the first and fourth moments using $\mathbb E Z^4\le3(\mathbb E Z^2)^2$
for a sign sum $Z$.

At each opposite node take the gcd of its two masses, setting
$\gcd(0,0)=0$. The sum of child gcds minus the parent gcd is
at most the absolute determinant: it is zero for proportional
vectors, and otherwise the determinant is a nonzero multiple of
the product of the two positive gcds. Thus
$$
\sum_{i:a_i=0}v_i\le\sum_i\gcd(a_i,b_i)
\le H+\gcd(|a|_1,|b|_1)\le 0.53V .
$$
So the support of $a$ carries at least $0.47V$. By Cauchy–Schwarz
and nonconcentration it contains at least $0.47^2m/k^{1/8}$
coordinates. The smaller children in one band are disjoint
since each has size at most $W$. This proves (2).

## 3. The cost of stopping

Fix $m\le t\le n$, put $\ell=t/m$, and take a constant $x\ge1$.
Use density $p=x^2t/n$. For a subtree with right $t$-part counts
$v$ of total $U$, define
$$
R(v)=\|(v_i-pU)_+\|_2 .
$$
The root has zero excess, and the clipped part of any vector has
norm at most $\sqrt p\,U$ by bounding the sum of its squares.
Thus $Q_L(m,t)$ is at most $x\sqrt{nt}$ plus the sum of
$R(a)+R(b)-R(v)$ over left splits above $m$.

Fix such a split $u$, with children $a,b$, and put
$\lambda=|a|_1/U\le1/2$ by choosing the smaller child first.
In the contracted right tree measure mass by labels belonging to
$u$. Write $g=pU$. Stop paths at terminals or at mass below $g$,
allowing also some early stops at mass at least $g$, called
exceptional groups. Ignore zero masses. For stopped masses $V_i$
with first-child counts $a'_i$ set $z_i=a'_i-\lambda V_i$.
If the exceptional groups have masses at most $K$ and total
mass $M_u$, then
$$
R(a)+R(b)-R(v)
\le 2\|z\|_2+2\lambda\sqrt{K M_u}. \tag{3}
$$
Here is the detail important for small children. In ordinary
groups the parent excess is unchanged by grouping: either there
is one coordinate or the mass is below $g$. The norm of the
child excesses in the group is bounded by the positive excess
of the grouped sum, hence by the respective fraction of the
parent excess plus $|z_i|$. In exceptional groups keep the original
coordinates. The positive part of $a_j-\lambda v_j$ has norm
at most $a'_i\le\lambda V_i+|z_i|$ there, and that of
$b_j-(1-\lambda)v_j$ has norm at most $\lambda V_i$.
Use $(a_j-\lambda g)_+\le\lambda(v_j-g)_++
(a_j-\lambda v_j)_+$ and similarly for $b$. Applying the triangle
inequality to the vectors of group norms proves (3).

Along an edge of positive masses $N\to X$ the first-child
proportion changes by $\pm d_j/(NX)$, where $d_j$ is the
determinant at the parent. Thus $z_i$ is a linear combination
of the restricted row with absolute coefficients $V_i/(NX)$
on its path. Drop edges with empty siblings. Each coefficient
row sums to at most one by $1/(NX)\le1/X-1/N$. A coefficient
column sums to at most $2/N$, since the stopped descendants
through each child have total mass at most that child's mass.
Consequently
$$
\|z\|_2\le \sqrt{6/g}\ E_u(t)
$$
by weighted Cauchy–Schwarz (the squared operator norm is at most
the product of the maximum absolute row and column sums).
If each path uses at most $J$ splitting nodes with $g\le N\le K$,
the same argument applied separately above $K$ and below gives
$$
\|z\|_2\le\sqrt6\left(K^{-1/2}+\sqrt{J}/g\right)E_u(t). \tag{4}
$$
Indeed each low-mass coefficient is at most $1/g$.

## 4. Choosing exceptional groups

Take a left band $km<U\le2km$. Hence
$x^2\ell k<g\le2x^2\ell k$. First suppose $\ell\le k^{1/32}$.
Set
$$
K=2x^2\ell k^{1+1/32},\qquad J=\lceil k^{1/2}\rceil .
$$
Descend ordinarily until reaching mass at most $K$.
At a first such node with mass at least $g$ that is not a terminal,
use the following rule. Sizes in the next instructions refer to
**all** its right labels, whereas masses refer to $u$ only.

1. If its size exceeds $mk$, stop there exceptionally.
2. Otherwise explore below it, including the node itself, stopping
   at terminals, masses below $g$, or concentrated nodes of §2.
   Count the splits performed in this exploration. If there are
   more than $J$, discard this exploration and stop exceptionally
   at the first node instead.
3. Otherwise keep the exploration, making each stop at a
   concentrated nonterminal of mass at least $g$ exceptional.

Every path now meets the hypothesis of (4). For a fixed $u$ the
first nodes of step 1 are disjoint and number at most $m/k$.
The discarded explorations in step 2 are disjoint and their
splits are counted in (2), because right nonterminals have size
greater than $t\ge m$. Thus steps 1 and 2 together contribute
at most
$$
K\left(\frac m k+
O\left(\frac{Am k^{1/8}(1+\log k)}{J}\right)\right)
=O_x(AU k^{-1/4})
$$
to $M_u$, using $K\le 2x^2 k^{1+1/16}$.
For step 3, let $Z$ be the union of concentrated right nodes.
Its contribution is at most $|u\cap Z|$.

For a leaf in this band, the sum of $\lambda$ over its ancestors
in the band is at most two. Indeed the smaller child's size is
at most the size lost when going to the child containing the
leaf, and the losses telescope from at most $2km$ with all
denominators greater than $km$. Hence
$$
\sum_u\lambda U\le2n,\qquad
\sum_u\lambda M_u=O_x(An k^{-1/16}).
$$
By Cauchy–Schwarz the second term of (3), summed over this band
and divided by $\sqrt{nt}$, is at most
$$
\frac{2\sqrt K}{\sqrt{nt}}
\sqrt{\frac{2n}{km}\ O_x(An k^{-1/16})}
=O_x(\sqrt A\, k^{-1/64}). \tag{5}
$$
In particular the estimate uses no bound on the number of left
splits in the band.

## 5. Summation

By (1), the sum of $E_u(t)$ in the band is at most an absolute
constant times $A\sqrt{nt}(1+\sqrt{k/\ell})$ (truncate the
upper endpoint at $n$ if needed). Thus (4) contributes to the
normalized estimate at most
$$
O\left(A(1+\sqrt{k/\ell})
\left[\frac{1}{x\sqrt\ell\,k^{1/2+1/64}}
+\frac{1}{x^2\ell k^{3/4}}\right]\right)
=O((A/x)k^{-1/64}).
$$
For bands with $\ell>k^{1/32}$ use no exceptions and the ordinary
$\sqrt{6/g}$ bound. Their normalized contribution per band is
$$
O\left(\frac A x
\left[\frac1{\sqrt{k\ell}}+\frac1\ell\right]\right)
=O((A/x)k^{-1/32}).
$$
All three series converge over dyadic $k$. The same estimates
hold in the other direction. Taking the supremum gives
$$
A\le x+C A/x+C_x\sqrt A
$$
with $C$ absolute and $C_x$ independent of $n$. First fix
$x>2C+1$; the resulting quadratic inequality bounds $\sqrt A$
absolutely. Section 1 now gives the assertion.

This argument is analytic. It builds on #15547, #15604, #15607
and #15642, including the gcd observation from #128. Prepared
by @mv2sa with opencode, gpt-6.3-astra.
