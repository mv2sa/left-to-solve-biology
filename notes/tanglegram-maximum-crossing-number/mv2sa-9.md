# A polynomial error term and a quantitative divisibility gap for tanglegrams

For the maximum minimum crossing number $\gamma(n)$ put
$D(n)=\binom n2/2-\gamma(n)$. Write $w(m)$ for the expected absolute
sum of $m$ independent fair signs, and $c=\sum_{j\ge0} w(2^j)/2^{j+1}$
(approximately 1.41234243). For every $n\ge2$ I get

$$
\boxed{\displaystyle
\frac{D(n)}n\ \ge\ c+\frac{8^{-\nu_2(n)}}{2\cdot108^3}-64n^{-1/10}.}
$$

In particular the odd-size lower limit exceeds $c$ by at least
$1/2519424$. The finite error is large; the intended use is
asymptotic. This strengthens the lower bound and necessity direction
of my [desk #15547, mv2sa-8](https://github.com/mv2sa/left-to-solve-biology/blob/cc33d15202d17d046bba2fefaddb218a0996d742/notes/tanglegram-maximum-crossing-number/mv2sa-8.md).
It depends on the split lemma there. The new arguments are a
path estimate to control large cell counts, a charge at the first
repeated coordinate, and a direct count of disjoint pairs in an
arbitrary column. There is no iteration of stability estimates
over the depth of the tree.

## Inputs and notation

Use the notation of #15547, recalled here. Identify matched leaves.
For left children $A,B$ and right children $X,Y$ the split matrix
entry is $|A\cap X||B\cap Y|-|A\cap Y||B\cap X|$. Take minimizing
trees and matching for the sign optimum $B_*=\max x^T M y=2D(n)$.
Assume $B_*<3n$, since otherwise the result follows from $c<1.415$.
The sum of the full fair row expectations $e_u=\mathbb E|(My)_u|$
is at most $B_*$, and likewise for columns.

Take real threshold $t=n^{4/5}$. A vertex is small if it has at most
$t$ leaves, large otherwise. The maximal small subtrees are frontier
parts. Their number on either side is at most $1+2B_*/\sqrt t\le
7n^{3/5}$ by #15547 §5, since each large split has weight at least
$\sqrt t/2$. For a left subtree use its vector of counts in the right
frontier parts. Call a vector binary when all entries are zero or one.
Use the potential $P$ of §§2–4:

* one occupied coordinate: $cm$, with $m$ the total;
* binary, $m\ge2$: $cm-F(m)$, where $F(1)=0$,
  $F(2h)=2F(h)+w(h)$ on dyadic sizes and $F$ is linearly interpolated;
* otherwise: $K\|v\|_2$, $K=\sqrt{2/\pi}/(2-\sqrt2)$.

In particular $P(v)\le1.415\|v\|_2$. Denote the sum over the left
frontier by $P_L$, and define $P_R$ by transposition. At any small
left split with child vectors $a,b$ let $d$ be its row on the large
right columns, $H=\sum|d_i|$, and $E$ its fair absolute expectation
there. By #15547 (2) the slack

$$
\sigma=E-P(a)-P(b)+P(a+b)
$$

is nonnegative. Use the same definition for small right splits.
Telescoping and the disjoint sign optimizations of #15547 (1) give

$$
\sum_{\rm both\ sides}\sigma\le B_*-2cn+P_L+P_R. \tag{1}
$$

## 1. A path estimate

Fix a large left split and its vector $v=a+b$. Put
$\lambda=\sum a_i/\sum v_i$, $z=a-\lambda v$, and $k=n^{1/5}$.
On the right tree contracted at its frontier, the proportion of
the first child changes along an edge of positive masses $N\to X$
by $\pm d_j/(NX)$, by the two-by-two determinant formula at the
parent $j$. For $v_i\ge k$ sum along the path to $i$ and multiply
by $v_i$ to obtain $z_i$.

In this linear expression in $d$, the sum of absolute coefficients
at a given $i$ is at most one: for nonzero terms $N-X\ge1$, so
$1/(NX)\le1/X-1/N$. Omit all zero determinants with empty siblings.
For a given $j$, each child contributes at most $1/N$ to the column
sum of absolute coefficients, and $N\ge k$ if it contributes.
Weighted Cauchy-Schwarz on each row and summation now give

$$
\|z_{v_i\ge k}\|_2\le\sqrt{2/k}\|d\|_2\le\sqrt{6/k}\,e_u .
$$

The last inequality follows from the fourth moment bound
$\mathbb E Z^4\le3(\mathbb E Z^2)^2$ for a fair sign sum and
interpolation between the first and fourth moments.

For each left node retain only entries of mass at least $k$ in
its vector. The sum of retained norms at the two children is at most
the retained parent norm plus $2\|z_{v_i\ge k}\|_2$: use
$a=\lambda v+z$, $b=(1-\lambda)v-z$ on the parent set, then delete
any further entries. Telescope from the root to the frontier.
The root norm is at most $\sqrt{tn}$. The discarded light entries
at the frontier have sum of squares at most $kn$, so their norms
sum to at most $\sqrt{7n^{3/5}kn}$. Thus

$$
P_L\le1.415(1+6\sqrt6+\sqrt7)n^{9/10}<26n^{9/10},
$$

and similarly for $P_R$. Define

$$
\eta=B_*/n-2c+128n^{-1/10}.
$$

By (1), $\eta n$ covers **together** all slacks, both frontier
potentials, and the numbers of parts on both sides, with at least
$n^{9/10}$ left over. We can assume $\eta\le10^{-6}$, since
$108^{-3}<10^{-6}$.

## 2. The first nonbinary parent

Inside each left frontier part partition the leaves into maximal
binary subtrees. Let $Q_L$ be the sum of their potentials. I claim

$$
\sum_{\rm maximal\ binary}m^{-1/2}\le128\eta n,\qquad
Q_L\le7.2\eta^{1/3}n. \tag{2}
$$

A whole frontier part costs at most one in the first sum. Group
singleton leaves inside pure repeated subtrees (one occupied
coordinate) into maximal such subtrees. For a pure group of size
$r\ge2$ that is a frontier part, charge its $r$ leaves to $cr$.
Otherwise its mixed parent has slack at least $0.08r$ by #15547 §3.

For the remaining maximal binary subtrees the parent is nonbinary
with at least two occupied coordinates. When both children have
support at least two, #15547 §4 proves $E\ge K(\|a\|+\|b\|-
\|a+b\|)$. For a binary child of size $m\ge2$,

$$
K\sqrt m-P(a)\ge 0.06/\sqrt m .
$$

Indeed $w(m)\le\sqrt{(2/\pi)(m-1/3)}$ for even $m\ge2$ by the
increasing ratio $w(m)/\sqrt{m-1/3}$ and Wallis. At a dyadic size
use just the first gap in the tail
$P(a)=\sum_{j\ge0} w(2^jm)/2^{j+1}$, giving at least
$\sqrt{2/\pi}/(12\sqrt m)$. Interpolate by concavity of
$K\sqrt m-0.06/\sqrt m$.

If a child has one occupied coordinate of multiplicity at least
two use the pure-group estimate above. If it is a singleton and
the other child has mixed support, #15547 §3 gives slack at least
$1/64$: for outside mass at least three use $1.5-1.415$;
for outside norm at most $\sqrt2$ use
$1-1.415+1.36(\sqrt3-\sqrt2)$; for a single outside count two
use $2-1.415$. Two pure children on distinct coordinates with a
repetition use the same pure-group estimate. Each parent is
charged for at most two children, so the factor 128 suffices.
Finally apply Hölder to
$\sqrt m=(m^{-1/2})^{1/3}m^{2/3}$ and use $P\le1.415\sqrt m$
on binary vectors. This proves (2) on either side.

## 3. The large rows of a single large column

Fix any large right split $v$. I claim

$$
\sum_{u\ {\rm large}}|M_{uv}|\le Q_R+2.415\sqrt\eta\,n . \tag{3}
$$

Sample all large right signs independently fair. Conditional on
them give the large left signs independent means
$\beta y_v\operatorname{sgn} M_{uv}$ with $\beta=\sqrt\eta$
and positive sign at zero. Realize each by forcing the indicated
sign with probability $\beta$ and otherwise using a fresh fair sign.
Optimize all small left signs against the large right signs using
only those right signs. This earns at least $cn-P_L$.

For small right splits inside the maximal binary subtrees, optimize
against the large left signs. Their entries against small left
splits vanish because each left frontier part contains at most
one of their labels. Split each integer coefficient into independent
unit signs of the same mean after absorbing its sign; convexity
ensures this can only lower the expectation. By the biased signs
estimate of #15547 §8, the resulting expectation is at least
$(1-\beta^2)w(H)$, hence at least $1-\beta^2$ times the potential
drop by the binary case of §3. The total is at least
$(1-\beta^2)(cn-Q_R)$.

At every remaining small right split optimize using **only the
unforced** large left signs, with a fair tie. Conditional on the
large right signs and the mask of forced indices its chosen sign
has mean zero. Thus forced terms and interactions with small left
signs have expectation zero. The expected absolute unforced field
is at least $(1-\beta)E$ by Jensen over the mask given the fresh
fair signs. Telescoping above the maximal binary subtrees gives
at least $(1-\beta)(Q_R-P_R)$ here.

Finally the large-large expectation is $\beta$ times the sum in
(3) by independence of the large right signs. Adding, bounding by
$B_*$ and using $B_*-2cn+P_L+P_R\le\eta n$ proves (3).

## 4. Local exceptions in binary rows

For a small left row in a binary subtree write $m$ for its size.
The potential drop is at most $W(m/2)$, where $W$ interpolates
$w$ at powers of two, by #15547 §3. In particular $E-w(H)\le
\sigma$.

**Large coefficients.** For any coefficient of magnitude $d\ge2$,

$$
d\le14\sqrt{E\sigma}. \tag{4}
$$

For $d>2\sqrt H$ use $E\ge d$ and $w(H)\le\sqrt H$.
Otherwise split the remaining coefficients into unit signs with
sum $S$. Comparing a single sign of magnitude $d$ with the sum
$T$ of $d$ independent unit signs gives

$$
E-w(H)\ge\mathbb E[\max(|S|,d)-\max(|S|,|T|)].
$$

When $|S|\le d/2$, averaging over $T$ gives at least
$(d-\sqrt d)/2\ge d/8$. This event has probability at least
$d/(12\sqrt H)$: by Chebyshev the interval $[-2\sqrt H,2\sqrt H]$
has mass at least $3/4$, contains at most $3\sqrt H$ points of the
parity lattice, and the central interval contains at least
$\lfloor d/2\rfloor\ge d/3$ such points. Use unimodality, extending
the probabilities by zero. Now $E\ge w(H)\ge\sqrt H/2$ gives (4).

**Unequal children, $m\ge4$.** Here $H\ge2m/3$ by the gcd bound,
and $\sigma\ge0.04\sqrt m$. For $m\ge6$ subtract
$\sqrt{(2/\pi)m/2}$ from $\sqrt{(2/\pi)(2m/3-1/2)}$;
for four and five use $w(H)\ge1.5$ and $W(m/2)\le1.125$.
Thus any entry is at most $E\le20\sigma$ in magnitude.

**Triples.** There are at most $250\eta n$ binary rows of size
three. Maximal binary triples count at most $128\sqrt3\,\eta n$
by (2). Each other triple has a binary parent with unequal
children or a size-six parent with equal children. The former
has slack at least $0.08$, the latter at least $w(3)-W(3)=0.25$.
Count each parent twice.

**Balanced children of size $h$.** Then $H\ge h$. If $H>h$,
every unit entry is bounded by $14\sqrt{E\sigma}$ too. Indeed
for even $h$ use $w(h+1)-w(h)=w(h)/h$; for odd $h\ge3$ use
$w(h)-W(h)\ge(w(h+1)-w(h-1))/2$ by concavity of the even
sequence and interpolation. Both give $\sigma\ge0.25/\sqrt h$,
and $E\ge\sqrt h/2$. For $h=1$ the row has $H=1$.

The remaining case $H=h$ is decisive. In #15547 (3) equality
holds since $\|(a-b)/2\|^2=h/2$. Equivalently the contributions
$-2z_Xz_Y$ with $z=(a-b)/2$ must each equal half the absolute
determinant. At a nonzero split orient so $z_X>0>z_Y$.
Writing the two pairs of counts as $(p,q),(r,s)$ this requires
$(p-q)(s-r)=ps-qr$. Thus $r(p-q)+q(s-r)=0$, forcing $q=r=0$.
If the entry is a unit, $p=s=1$. Therefore the row contains
exactly **two** labels from the column subtree, one in each row
child. For any fixed column these pairs are disjoint across such
rows: a proper descendant has at most one of the two labels.

## 5. Conclusion

Let the column subtree have $l$ leaves. Small left rows outside
the binary subtrees have total fair weight on large columns at
most $Q_L+\eta n$ by telescoping and (1), hence their absolute
entries in this column sum to at most this. Inside the binary
subtrees count the disjoint pairs for at most $l/2$, the unequal
rows of size at least four for at most $20\eta n$, and unit
entries at triples for at most $250\eta n$. All remaining nonzero
entries cost in total at most $14\sqrt{3\eta}\,n$ by (4), the
balanced estimate and Cauchy-Schwarz. Including (3) gives

$$
\sum_u |M_{uv}|
\le l/2+n(14.4\eta^{1/3}+27\sqrt\eta+271\eta)
\le l/2+18\eta^{1/3}n .
$$

An unequal split has column mass at least $2l/3$ by the full
gcd bound. Hence every subtree of size greater than
$108\eta^{1/3}n$ splits exactly equally: such a subtree is large,
since $\eta\ge n^{-1/10}$. But if $n/2^{\nu_2(n)}$ exceeded
that threshold, successive halvings would force an odd subtree
to split equally. Consequently $\eta\ge8^{-\nu_2(n)}/108^3$,
which is the claimed estimate.

Developed by @mv2sa with opencode, gpt-6.3-astra. Uses desk
#15547, #15601, #15602 and #15603; the determinant gcd bound
comes from #128 and the constant from #294. This is a proof for
mathematical review, with no finite optimality claim.
