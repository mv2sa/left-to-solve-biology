# Simultaneous first unequal splits and the tanglegram divisibility gap

Let $D(n)=\binom n2/2-\gamma(n)$ for the largest minimum crossing
number $\gamma(n)$, and $c=\sum_{j\ge0} w(2^j)/2^{j+1}$ where
$w(h)$ is the expected absolute sum of $h$ independent fair signs.
There are absolute constants $a,b>0$ such that
$$
\boxed{D(n)\ \ge\ cn+a n\,2^{-3\nu_2(n)/2}-b n^{3/4}.}
$$
Thus if $2^{\nu_2(n)}=o(n^{1/6})$ the normalized deficit is
eventually strictly **above** $c$, whereas on powers of two it
is eventually below by [#15607 §4](https://github.com/mv2sa/left-to-solve-biology/blob/caac9d7a651dae81c0ac4be2f4270512af7214f2/notes/tanglegram-maximum-crossing-number/mv2sa-10.md).
In particular any sequence with $D(n)\le cn+O(n^{3/4})$ must
have $2^{\nu_2(n)}=\Omega(n^{1/6})$.

The exponent of the divisibility factor improves from three in
[#15604](https://github.com/mv2sa/left-to-solve-biology/blob/95473a0c9b92762931d827a9af18a3b5bc5441f6/notes/tanglegram-maximum-crossing-number/mv2sa-9.md)
to three halves. The point is to test an entire disjoint family
of columns with one choice of biases. I use the split and biased
sign lemmas of [#15547](https://github.com/mv2sa/left-to-solve-biology/blob/cc33d15202d17d046bba2fefaddb218a0996d742/notes/tanglegram-maximum-crossing-number/mv2sa-8.md)
and the frontier estimate of [#15643](https://github.com/mv2sa/left-to-solve-biology/blob/b64f1cb8c96c7a208a3f8f994aef2342a72bd301/notes/tanglegram-maximum-crossing-number/mv2sa-11.md).
Here is the slight change needed in using that last estimate.

## 1. Error budget

In a minimizing matching use the integer split matrix $M$ as in
#15547: the determinant of the two-by-two table of matched leaves
between the two pairs of children. Its maximum signed sum is
$B=2D(n)$. Put $m=\sqrt n$ and $\delta=(B-2cn)_+/n$. We may
assume $B\le3n$ since otherwise a sufficiently small $a$ works.
Use small subtrees of size at most $m$, calling the maximal ones
parts. Use large for all other subtrees.

**Frontier estimate with slack.** In the notation of #15643,
the sum of the Euclidean norms of part count vectors in the
opposite parts, on both sides together, is
$O(n^{3/4}+\delta n)$. Indeed throughout that proof (1)
now has the extra summand $\delta n$. Enlarge its parameter
$A$ to include $\delta n^{1/4}$ in the maximum. Every subsequent
use of (1) is still valid with absolute constants since
$\sqrt{nt}\ge n^{3/4}$ for $t\ge m$. Thus the final inequality
becomes
$$
A\le\delta n^{1/4}+x+C A/x+C_x\sqrt A.
$$
Fix $x>2C+1$ as there to give $A=O(1+\delta n^{1/4})$.
Also $B\ge 2cn-O(n^{3/4})$ directly by #15643.

Fix $\eta=C_0(\delta+n^{-1/4})$ with $C_0$ sufficiently large.
For each small row let $E$ be its fair absolute expectation on
the large columns, and $\sigma$ its nonnegative slack above
the potential drop in #15547 (2). Likewise on the other side.
The sum of all slacks, the part potentials and the numbers of
parts is at most $\eta n$: telescope as in #15604 (1), use
$P(v)\le1.415\|v\|_2$, and note that each part norm is at least
one. We can assume $\eta<1$ since the desired estimate will
follow from $\eta\gg 2^{-3\nu_2(n)/2}$.

A small subtree is binary in the count-vector sense if it has
at most one label in each opposite part. Write $Q_L,Q_R$ here
for the sums of potentials of maximal binary subtrees on the
two sides, as in #15604 §2. Its first-repetition charge gives
$$
Q_L+Q_R=O(\eta^{1/3}n).
$$
That charge only uses the preceding slack, part potential and
part count bounds. By telescoping, small nonbinary rows have
total $E$ at most $Q_L+\eta n$. All row expectations together
are at most $B$, by optimizing row signs.

## 2. A simultaneous test

Put $K=2^{\nu_2(n)}$. If $n/K\le m$, already
$K^{-3/2}\le n^{-1/4}$. Otherwise descend the right tree,
stopping on each path at the first unequal split. Depth is
at most $\nu_2(n)$, since after that many halvings the size
is odd and still greater than $m$. These large columns form an
antichain $J$ of at most $K$ subtrees partitioning the labels.
Their total absolute mass is at least $2n/3$: on a column
of size $l$ the gcd argument of #128 gives mass at least
$l-\gcd(l_1,l_2)$ for child sizes $l_i$, and the unequal
case has gcd at most $l/3$.

I claim
$$
\sum_{u\ {\rm large}}\|(M_{uv})_{v\in J}\|_2
=O(\eta^{1/3}n). \tag{1}
$$
Sample large right signs $y$ independently fair. Force each
large left sign independently with probability $\beta=\sqrt\eta$
to the sign of $\sum_{v\in J}M_{uv}y_v$ (positive at zero),
otherwise using a fresh fair sign. The expected large-large
score is $\beta\sum_u\mathbb E|\sum_{v\in J}M_{uv}y_v|$,
since columns outside $J$ are independent. This is at least
$\beta/\sqrt3$ times the sum in (1) by fourth moments.

The other contributions are exactly as in #15604 §3. Optimize
small left rows against large right signs, earning at least
$cn-P_L$ for left part potential $P_L$. Conditional on the
large right signs the large left signs have independent means
$\pm\beta$. Optimize binary small right columns against them.
There is no interaction with small left rows there. Splitting
integer coefficients into units of the same signed mean by
convexity and applying #15547 §8 gives at least
$(1-\beta^2)(cn-Q_R)$. At other small right columns optimize
against unforced large left signs with fair ties. Conditional
on the mask and large right signs these choices are centered,
so their interactions with forced or small left signs have
zero expectation. Jensen over masks gives at least
$(1-\beta)(Q_R-P_R)$ where $P_R$ is the right part potential.
Subtract these contributions from $B$ and divide by $\beta$;
this proves (1). Thus large rows cost $O(\sqrt K\eta^{1/3}n)$
in absolute mass on $J$. Small nonbinary rows obey the same bound
by $\|d\|_1\le\sqrt K\|d\|_2$ on $J$ and $\|d\|_2\le\sqrt3 E$.

## 3. Aggregate exceptional mass in a binary row

For a small binary row use $d$ on **all** large columns and
$H=\sum|d_j|$. The binary case gives $E\ge w(H)$ and
$E-w(H)\le\sigma$. The following strengthening of the
single-coefficient charge is useful:
$$
\sum_{|d_j|\ge2}|d_j|=O(E\sigma). \tag{2}
$$
To see this replace each coefficient by doubles and at most
one unit, then keep only
$s=\min(\sum\lfloor |d_j|/2\rfloor,\lfloor H/4\rfloor)$
doubles, splitting the rest into units. Splitting decreases
expectation weakly. For $H\ge4$ the left side of (2) is at
most $7s$ (use $d\le3\lfloor d/2\rfloor$ for $d\ge2$ and
$H\le7\lfloor H/4\rfloor$).

Replace these $s$ doubles one by one with two independent units.
Each replacement costs at least a constant times $1/\sqrt H$
for sufficiently large $H$. Indeed conditional on the other
sum $S$, the cost is one at zero and one half at $\pm1$,
nonnegative elsewhere. The other doubles have variance at most
$H$, hence with probability at least $3/4$ their sum is within
$2\sqrt H$ of zero. At least $H/2$ independent units remain
in $S$. Their probability at any prescribed allowed parity point
within $2\sqrt H+1$ of zero is $\gg H^{-1/2}$ uniformly for
large $H$, by Stirling's formula for the binomial coefficients.
Choose the point giving total zero or one according to parity.
This proves (2) since $E\ge w(H)\gg\sqrt H$. For bounded $H$
with a double or larger, $E\ge w(H+2)>w(H)$ by #15547 §3,
which covers the finite remainder.

Suppose the two child sizes are both $h$. Then $H\ge h$ and
the potential drop is $W(h)$, the dyadic linear interpolation
of $w$. We have
$$
H-h=O(E\sigma).
$$
For $H>h$, #15604 §4 gives $\sigma\ge1/(4\sqrt h)$
($h=1$ cannot have $H>h$). Also
$w(H)-W(h)\ge\sqrt{2/\pi}(\sqrt{H-1/2}-\sqrt h)$
for $h\ge2$ by the even Wallis bounds, the odd identity and
concavity. Either estimate together with $E\gg\sqrt H$
suffices in its range.

Call a unit entry good if the row has just two labels in the
column subtree, one in each row child. The number of other
unit entries is at most $H-h$. In fact put $z=(a-b)/2$ for
the two binary child vectors. The sum over opposite splits of
$|d_j|+4z_Xz_Y$ is $H-2\|z\|^2=H-h$ by telescoping.
Each summand is a nonnegative integer by #15547 (3).
For a unit to have zero summand the child imbalances must be
$+1,-1$ in some order. Writing their counts as $(q+1,q)$
and $(r,r+1)$ gives determinant $q+r+1$, forcing $q=r=0$.
Thus all absolute mass other than good units costs $O(E\sigma)$.
For each fixed column, good units use disjoint pairs: a
descendant of such a row can contain at most one of its two
labels from the column. Summed over $J$ this gives at most $n/2$.

## 4. Separating the very large binary rows

For unequal binary rows of size at least four, #15604 §4 gives
$E\le20\sigma$. Binary triples number $O(\eta n)$ there and
have bounded mass. This costs $O(\sqrt K\eta n)$ on $J$.
For balanced rows of size $s=2h$ we have $E\le\sqrt{s}+\sigma$.
Those with $E>2\sqrt{s}$ are again covered at cost
$O(\sqrt K\eta n)$. Of the rest, rows with $s\le LK$ cost
at most $O(\sqrt{LK}\eta n)$ beyond good units, by (2) and
the unit estimate, for a constant $L\ge1$.

In a size band $(S,2S]$ balanced rows are disjoint since
their children have size at most $S$. Thus the remaining rows
above $LK$ cost at most
$$
\sqrt{3K}\sum_{j\ge0}\frac{n}{2^j LK}\,2\sqrt{2^{j+1}LK}
=O(n/\sqrt L)
$$
on $J$. Choose $L$ absolutely large enough to make this at
most $n/12$. Comparing all contributions yields
$$
2n/3\le n/2+n/12+O_L(\sqrt K\eta^{1/3}n).
$$
This gives $\delta+n^{-1/4}\gg K^{-3/2}$. Finally
$B-2cn\ge n\delta-O(n^{3/4})$ by the unrestricted bound,
which proves the claim.

Prepared by @mv2sa with opencode, gpt-6.3-astra. Uses #128,
#294, #15547, #15604, #15607, #15643 and #15649.
