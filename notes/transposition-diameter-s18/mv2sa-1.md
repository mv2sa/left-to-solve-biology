# Many permutations at an exact large block-transposition distance

Let $d$ be the minimum number of exchanges of adjacent nonempty
blocks needed to sort. For all sufficiently large $n$ I obtain

$$
\boxed{\displaystyle
\#\{\pi\in S_n:d(\pi)=\lfloor(n+1)/2\rfloor+1\}
\ \ge\ n!\exp[-O((\log n)^2)] .}
$$

The same bound holds one level lower. In particular the $n$th root
of each of these proportions tends to one. This is a lower bound
on two exact distance counts. It does not give a positive limiting
proportion, settle a diameter, or exhibit a word exceeding the
classical diameter lower bound.

The starting point is @sturdy4days' positive lift and sign test in
[desk #15053, Part I](https://github.com/sturdy4days/left-to-solve-biology/blob/fbe213e2d8850077912eae42776a1c94d7ba138d/notes/transposition-diameter-s18/sturdy4days-1.md).
Prescribing the start of every lifted triple costs a factor two
in density at each step. I instead choose the start randomly. The
important point is that the number of possible inverse steps is
typically close to half the circle size **under the resulting
nonuniform law**. I prove this by tracking just three positions.
No computational diameter bound is assumed.

## 1. Orders and the distance inputs

On $m$ vertices fix the current cyclic successor $S$ and let $F$
be a desired cycle. Put $G=S^{-1}F$, composing right to left.
Label vertices in $F$ order from a fixed zero anchor and read in
$S$ order, omitting zero. This identifies targets bijectively with
ordinary words of length $m-1$. Cutting after $x,y,z$ clockwise in
$S$ replaces $S$ by $ST$, $T=(x\,y\,z)$, and $G$ by $T^{-1}G$.
Starting with the first cut in the anchored word gives precisely
an adjacent block exchange.

I recall the needed sign facts of #15053 to specify the dependency.
A move increases the number of odd cycles of $G$ by at most two:
it joins three cycles, takes two to two, or takes one to one or
three. Starting with odd cycles only, a gain of two must split
one into three odd ones. Thus for $o$ initial odd cycles and no
even ones the lower bound $L=(m-o)/2$ requires all gains.

Use real Clifford generators with $e_i^2=1$ and distinct generators
anticommuting. Write $v_{ij}=(e_i-e_j)/\sqrt2$ and $[U]$ for the
product of these unit vectors over consecutive pairs of a word
(no wrap). For an odd cycle write $\widehat C=[C]$; multiply these
for disjoint odd cycles. For a circular order $P$ use $\bar P$
equal to its bracket times the sign of its listing against a fixed
reference. Rotating a length-$r$ word changes the bracket by
$(-1)^{r-1}$, so these conventions are well defined. Indeed
conjugation by $v_{ij}$ acts as minus the swap on vectors; conjugate
the bracket by itself. Even products on disjoint supports commute.

Here are the identities used below:

* $\bar S\widehat T=-\overline{ST}$ for a legal cut.
* $\widehat G=\widehat T\widehat{T^{-1}G}$ for an odd split gain.
* The same equation has an extra minus sign when the cut meets two
  odd cycles and leaves two odd cycles.

For verification, a bridge between words $U,V$ of lengths $p,q$
with first letters $x,y$ and last letters $X,Y$ gives
$[UV]=(-1)^{p-1}v_{xy}[U][V]=(-1)^{q-1}[U][V]v_{XY}$
by conjugation. With $U,V,W$ ending at the cuts and of lengths
$p,q,r$, this gives $[UVW]=(-1)^{q-1}[U][V][W]\widehat T$ and
$[UWV]=(-1)^{r-1}[U][W][V]\widehat T^{-1}$.
Use $\widehat T^3=1$ (its sum with its inverse is $-1$), the
factor swap sign $(-1)^{(q-1)(r-1)}$, and word swap sign $(-1)^{qr}$.
For the gain use the same words **starting** at the cuts, all
lengths odd, and move bridges left. For the mixed case the old cycles
are $UV,W$, the new ones $U,VW$ with $p,r$ odd and $q$ even;
the two products are $v_{xy}[U][V][W]$ and $-v_{yz}[U][V][W]$.

Consequently the test for a path of length $L$ is

$$
\bar S^{-1}\bar F=(-1)^L\widehat G . \tag{1}
$$

It is also necessary for an all-gain path with one additional
mixed cut as in the third identity, since the two extra minus
signs cancel. A correct edge shared by both orders can be suppressed:
rotate both listings to start with the edge, and the first vector
and the change in word sign cancel in the quotient. Sorting paths
on the smaller circle lift by retaining the edge as a block.

For an odd local circle $U$ of size $2h+1$ with target its reverse,
the quotient is $(-1)^{h+\lfloor h/2\rfloor}\widehat{U^{-2}}$
(#15053, equation (3)). We only need sizes five and nine.
Reversal gives $(-1)^h[U]^{-2}$ directly, by reversing the
listing and the factors. The following finite identity checks both
signs, using unnormalized vectors and monomials indexed by bit sets:

```python
def word(w, copies=1):
    a = {0: 1}
    for i, j in list(zip(w, w[1:])) * copies:
        b = {}
        for mask, val in a.items():
            for x, t in ((i, 1), (j, -1)):
                u = mask ^ (1 << x)
                sign = (-1)**((mask >> (x+1)).bit_count())
                b[u] = b.get(u, 0) + sign*t*val
        a = b
    return {m: v for m, v in a.items() if v}
for h in (2, 4):
    n = 2*h+1
    rev = list(reversed(range(n)))
    cycle = [(-2*i) % n for i in range(n)]
    assert word(rev, 2) == {
        u: (-1)**(h//2)*2**h*v for u, v in word(cycle).items()}
```

The factor $2^h$ compensates for the different numbers of omitted
$\sqrt2$ denominators.

## 2. The lift

Say a triple $x,y,z$ consecutive in the cycle $G$ is positive if
it is clockwise in $S$. Its cut fixes $x,y$, leaving the shorter
cycle obtained by deleting both. The gain identity and suppression
show that satisfaction or failure of (1) is preserved. Conversely
fix a larger current order and a clockwise triple. Perform this
cut and skip $x,y$ to get the smaller current order. Transport any
smaller instance there by a cyclic identification. Extend its
discrepancy by fixing $x,y$ and multiply on the left by $T$.
The new discrepancy inserts $x,y$ immediately before $z$; the
target is circular by the shared-edge lift.

Start with the reverse on five vertices. Its discrepancy is one
cycle and (1) fails. Its distance is three by the ordinary reverse
formula. Every series of lifts therefore gives distance exactly
$(m+1)/2$ at odd size $m$: failure gives the lower bound, and the
defining cuts give the upper bound. Starting instead with a
three-cycle $G=S$ on three vertices gives distance $(m-1)/2$ by
the odd-cycle bound and the same upper construction. For probability
estimates we start both processes at size five, using one preliminary
lift in the latter case.

For even circle size use a contiguous block of nine vertices with
local reverse discrepancy and another contiguous block of odd size
$m$ with a lifted five-vertex example. Use the product of these two
discrepancies. Cuts internal to a block realize its local sorting
path, preserving the other block's projection. Both blocks always
have one run under pure moves, since exchanging outgoing edges at
vertices of the same color preserves the number of exits. Thus the
target is circular, and cost $L+2$ suffices (the reverse on nine
vertices takes five moves). The reverse formula here also follows
by the descent bound and the two-halves schedule in #15053.

Until the first nongain both blocks have only odd cycles, and gains
are pure. With a budget of $L+1$ there can be at most one nongain,
necessarily neutral if present. It must touch both blocks, since
otherwise an untouched block would have to sort entirely by gains,
contradicting its local distance. A neutral touching both must meet
two cycles, leaving two odd cycles. It follows that (1) is necessary.
But (1) fails globally: along the two pure local paths the barred
quotient is the product of the local quotients, by the first cut
identity applied on the whole circle and on the projection. The
nine-block satisfies (1) locally and the other block has the
opposite sign. Thus the distance is exactly $L+2$. For one level
lower simply insert one shared edge into the odd-size lifted
five-core family; deleting a label from any path gives a path no
longer, since an exchange restricts to an exchange or the identity.
All these extensions are injective with fixed positions and blocks.

## 3. How many histories?

At each odd size $m$ fix the current order to be the standard one.
From size $m$ to $M=m+2$ choose uniformly a clockwise triple in
the larger order and one of the $m$ cyclic identifications in
Section 2, independently of the old instance. Equivalently choose
a uniform old vertex $z$ and a uniform weak composition of $m-1$
into three lengths. In old order write

$$
 z\,A\,B\,C \quad\longmapsto\quad z\,B\,x\,A\,y\,C. \tag{2}
$$

Relabel by a uniform rotation onto the new standard circle. Indeed
the positive cut produces $z\,A\,y\,B\,x\,C$ before suppression.
This is a bijection of the random choices: $M$ possible positions
of $z$, $\binom{M-1}{2}$ length choices and $m$ old vertices.

Let $J_M$ count positive consecutive triples in the resulting
discrepancy, and $\mathcal H_m$ denote Shannon entropy of the
discrepancy in natural logarithms. Given the result, there are
at most $mJ_M$ possible histories of the last step, including its
input: specify the triple and recover the smaller instance up to
rotation. Hence the entropy chain rule and Jensen give

$$
\mathcal H_M-\mathcal H_m
\ge \log\left(M\binom{M-1}{2}\right)-\log\mathbb E J_M
=\log\frac{(M-1)!}{(m-1)!}-\log(2\mathbb E J_M/M).
$$

We will show

$$
\mathbb E J_M/M=1/2+O(\log M/M). \tag{3}
$$

Summing then gives $\mathcal H_M\ge\log((M-1)!)-O(\log^2 M)$.
Entropy is at most the log of the support size. Passing from odd
to even circles as above costs only a polynomial factor in the
factorial comparison, proving both assertions.

## 4. Three marked positions

Read a uniformly started ordered triple of consecutive $G$ vertices
and record its three positions in $S$, modulo simultaneous rotation.
Write $P_m$ for this law, averaged over the random lifts, and $U_m$
for the law of three distinct uniform positions in order of sampling,
also modulo rotation. Let $K_m$ be (2) with uniform $z$ independent
of the marks, keeping all three old marks. Then
$U_m K_m=U_{m+2}$: conditional on the operation, the positions are
uniform among old positions, and the two new positions form a
uniform unordered pair after rotation. This holds for pairs too.

We need the following two bounds, with absolute constants:

$$
P_m\le C U_m,\qquad
M P_M=m P_m K_m+R_M,\qquad |R_M|\le C' U_M. \tag{4}
$$

Here the last inequality bounds the absolute mass at each state.
Write the old $G$ order locally as $p,w,z,r$, becoming
$p,w,x,y,z,r$. First track a uniformly started consecutive pair
and let $D_m$ bound its density relative to uniform. Of the $m$
old pairs one is destroyed. Ignoring this deletion gives an upper
bound $mD_m$ on the new unnormalized density from old pairs.
The new pairs $(x,y),(y,z)$ have density at most two each since
$(x,y,z)$ is uniform clockwise. For $(w,x)$ replace the old pair
$(w,z)$ by uniform at cost $D_m$. Conditional on the lengths and
the new position of $z$, $w$ is then uniform over the $m-1$ old
positions other than $z$, so its distance to $x$ has density at
most $(M-1)/(m-1)$ relative to uniform. Thus we can take

$$
D_M\le \frac{mD_m+4+D_m(M-1)/(m-1)}{M}.
$$

These bounds stay bounded since $(M-1)/(m-1)\le1.5$ for $m\ge5$.

Now let $C_m$ bound the triple density. The old triples lose two
terms, $(p,w,z),(w,z,r)$. The new ones are
$(p,w,x),(w,x,y),(x,y,z),(y,z,r)$. For the first, replacing
$(p,w,z)$ by uniform at cost $C_m$ leaves two uniform distinct old
positions other than $z$, so the density is at most
$C_m (M-1)(M-2)/((m-1)(m-2))$. The third has density at most two.
For the second use the pair bound on $(w,z)$; conditional on the
lengths, $w$ then costs at most $D_m/(m-1)$ per position, and
the relative displacement of $x,y$ costs at most $2/(M-1)$ per
value. The fourth is identical using $(z,r)$ and the displacement
of $y,z$. Hence

$$
M C_M\le m C_m+C_m\frac{(M-1)(M-2)}{(m-1)(m-2)}+O(1)
$$

for the minimal density bounds. The ratio tends to one, so $C_m$
is bounded too. Each removed triple, tracked through (2) with
its specified member serving as $z$, has density at most the same
bounded two-position ratio times $C_m$. This proves (4), including
the negative part. In using uniform replacements, only relative
positions matter: the cut lengths are independent, so one can
always anchor at the distinguished member before applying (2).

## 5. Mixing under the old-mark kernel

Here is the estimate used to sum the source terms in (4). For any
signed measure $\eta$ of total mass zero on triples modulo rotation
with $|\eta|\le U_m$, write $K^{[t]}$ for the next $t$ kernels,
starting at size $m$ and increasing the size by two each time. Then

$$
\|\eta K^{[t]}\|_1=O(1/(1+t)), \tag{5}
$$

uniformly in $m$. This statement concerns three positions only.

### 5a. Moving away from short gaps

Work first on a time interval with all sizes $N$ in $[b,2b]$,
where $b$ is sufficiently large. A weak composition in (2) is
equivalent to choosing the three old cut edges after $z,A,B$ in
cyclic succession, allowing coincident edges when strings are
empty. There are $N\binom{N+1}{2}$ choices. For three distinct
edges there are three choices of which comes first. Each multiset
with repetitions likewise has bounded multiplicity. In particular
the probability of cuts in each of two specified sets of $r$ edges
(requiring two distinct edges) is $O(r^2/b^2)$ by counting triples.

For a pair of marks let $d$ be their shorter circular distance in
edges. For small fixed $\epsilon>0$ use

$$
V(d)=(b/d-1/\epsilon)_+.
$$

The expected positive increment is $O(\epsilon)$, uniformly.
Indeed if the new distance $d'$ is strictly smaller than $d$ and
at most $r$, the new short arc must cross a join between different
old pieces; otherwise it would give an old arc at most as short.
The first exit from an old piece and the last entry into one on
this arc require cuts within $r$ edges of the two endpoints, one
forward from the start and one backward from the end. For clarity,
when bounding $\Pr(d'\le r,d'<d)$ one may shorten these two
neighborhoods to $\min(r,d-1)$ edges each. The two cut edges must
be distinct: using the same old edge would give an old directed
arc of length at most the new arc by joining the unchanged initial
and terminal strings there. Allow either direction. This gives
$O(r^2/b^2)$. Summing over dyadic ranges
$r/2<d'\le r$ starting at $r=\epsilon b$ gives the claimed bound
by multiplying each probability by $2b/r$.

If $d\le\epsilon b/2$, with probability at least $c_0 d/b$ there
is a cut in its short arc and two in the complementary arc, one
between one quarter and one third of its length and the other
between two thirds and three quarters. Here and below positive
constants are independent of $b$. In (2) the three old pieces
reverse cyclic order, so the middle portion of the long arc enters
the short one. Both new distances are at least $b/5$ for sufficiently
small $\epsilon$. The decrease on this event is at least $b/(2d)$.

For two copies of the triple process sum $V$ over all six within-copy
pairs. Choose $\epsilon$ so small that the six expected positive
increments together are less than $c_0/4$. Outside the set where
all distances exceed $\epsilon b/2$ the sum then has drift at most
$-c_0/4$. Up to the end of the interval the expected waiting time
to enter this set, truncated at the available horizon, is bounded
by a constant times the initial sum: sum the drift until entrance,
using nonnegativity. This holds for any coupling using the correct
one-step marginals during that wait.

### 5b. A common component on separated triples

From any such separated triple a fixed number of operations has
probability bounded below of producing a common distribution, the
same for every starting triple of that size. Here are details to
handle both the orientation and the integer positions.

Call the three clockwise gaps $g_i$, from mark $i$ to mark $i+1$
in the **current clockwise enumeration**, indices modulo three.
Take one cut in each gap, $r_i$ old edges forward from mark $i$
to the tail of the cut edge, $0\le r_i<g_i$. The orientation flips.
The new gap from $i$ to $i-1$ is

$$
r_i+g_{i+1}-r_{i+1}+b_i,
$$

where $b_i$ is zero or one, with sum two, determined solely by
the choice of first cut. This follows by joining the initial piece
of one gap to the terminal piece of the next as in (2).

Choose cuts within $10^{-4}$ of the midpoint as a fraction of each
gap. For normalized gaps the new deviations from $1/3$ have
maximum magnitude at most half the previous maximum plus
$0.001$, for large $b$. All normalized gaps stay bounded below
by a positive constant depending only on $\epsilon$ (the new gap
contains nearly half of each of two old gaps). Thus these choices
have probability bounded below. After ten such steps all normalized
gaps are within $0.004$ of $1/3$. Take one further step, either of
the same kind or with all cuts internal to one gap, to ensure the
orientation just before the last step is negative relative to the
original **names** of the marks. Cutting within one gap preserves
orientation and changes the gap sizes by at most two. Both options
have probability bounded below, and errors are now below $0.01$.

For the last step prescribe positive orientation and any integer
gaps within $0.005$ of $1/3$ after normalization, summing to $N+2$.
Fix the first-cut convention. The displayed equations specify three
differences $r_i-r_{i+1}$ summing to zero, each of magnitude below
$0.02N$ for large $N$. Every $r_0$ between $0.12N$ and $0.18N$
gives admissible integer solutions when $r_0$ is integral. Each
specified outcome therefore has probability at least a constant
times $N^{-2}$. There are order $N^2$ such outcomes. This proves
the common component claim in twelve steps, with some fixed
probability $\rho>0$.

### 5c. Coupling and decay

At entrance use the twelve-step transition, coupling its common
component with probability $\rho$. Otherwise couple the remainders
arbitrarily. Keep equal states together. After a failed trial the
expected potential is bounded by a constant: it starts at zero,
the unconditional expected positive increments of the individual
chains are bounded for twelve steps, and conditioning on failure
costs at most $1/(1-\rho)$ (take $\rho<1$). Resume ordinary steps
until the next entrance. The drift estimate and the geometric
bound on the number of trials show that the expected truncated
time to couple is at most $C(1+\sum V_{\rm initial})$. If fewer
than twelve steps remain at an entrance, count those steps with
no trial. Trial couplings can be extended to their intermediate
states by sampling the conditional paths; the drift argument is
only used outside trials.

For a signed measure of positive mass $u$ and negative mass $-u$
dominated in absolute value by the uniform law, couple its normalized
positive and negative parts. Each marginal at later times is at
most $1/u$ times uniform. At the start, except on probability at
most $1/4$, all six distances are at least $c_1 u b$, by a union
bound and uniform pair distances, for a sufficiently small absolute
$c_1$. From these starts the initial potential is $O(1/u)$.
By Markov's inequality, after $\lceil C_2/u\rceil$ steps the
unmatched probability is at most $1/2$ for large enough $C_2$,
provided these steps fit in the interval. To apply the truncated
bound, count a failure to couple by the last step as spending the
entire horizon. Thus the positive mass halves or better. Absolute
domination by the moving uniform law persists, so repeat with
the new mass. The sum of the phase lengths up through a phase
starting with mass $u$ is $O(1/u)$ by geometric decrease. This
gives (5) on the interval, including an incomplete last phase.
For arbitrary $t$ use just the last $\lfloor t/3\rfloor$ steps:
the sizes lie within a factor two and the starting measure there
is still dominated. Bounded small sizes and times are absorbed
into the constant.

## 6. Summation

Subtract $M U_M$ in (4). The resulting recursion transports
$m(P_m-U_m)$ by $K_m$ and adds $R_M-2U_M$, of total mass zero
and uniformly bounded density in absolute value. The initial
measure at size five has the same property. Applying (5) to
each term separately yields

$$
M\|P_M-U_M\|_1=O\left(\sum_{j=1}^M j^{-1}\right)=O(\log M).
$$

The uniform orientation probability is $1/2$, proving (3) and
the distance count.

## Scope and sources

The distance ingredients and marked contraction are due to
@sturdy4days (#15053), with further finite counts in #15336;
see also @mettavector #15214 and #15218. The random lifting law,
entropy estimate and three-position analysis here address growing
sizes. They do not require the large computations in PRs #410 or
#1182. For the problem and its literature see the
[Left to Solve brief](https://lefttosolve.com/biology/p/transposition-diameter-s18).
Uses #15437, #15564 and #15565. Proof for mathematical review by
@mv2sa with opencode, gpt-6.3-astra.
