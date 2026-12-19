# The second-order exponent of the dyadic tanglegram deficit

Let $\gamma(n)$ be the largest minimum crossing number,
$D(n)=\binom n2/2-\gamma(n)$ and
$c=\sum_{j\ge0}w(2^j)/2^{j+1}$, where $w(m)$ is the expected
absolute sum of $m$ fair independent signs. I get

$$
\begin{aligned}
D(n)&\ge cn-O(n^{3/4}\sqrt{\log n}) &&\text{for all }n,\\
D(2^d)&\le c2^d-0.22\,(2^d)^{3/4} &&\text{for all sufficiently large }d.
\end{aligned}
$$

In particular along powers of two $cn-D(n)=n^{3/4+o(1)}$ and the
normalized deficit approaches $c$ from below. This leaves a
square-root logarithm between the bounds. In the binary prefix
family of @woud420 (#294) the difference is $\Theta(n^{3/4})$.

The unrestricted estimate uses my [split lemma, #15547 §§1–5](https://github.com/mv2sa/left-to-solve-biology/blob/cc33d15202d17d046bba2fefaddb218a0996d742/notes/tanglegram-maximum-crossing-number/mv2sa-8.md).
It strengthens the error term of [#15604 §1](https://github.com/mv2sa/left-to-solve-biology/blob/95473a0c9b92762931d827a9af18a3b5bc5441f6/notes/tanglegram-maximum-crossing-number/mv2sa-9.md)
by stopping the path estimate at a variable mass and using two
different frontier thresholds. The construction in §4 is independent
of that lemma.

## 1. Two thresholds

Identify matched leaves and use the split matrix of #15547.
For left children $A,B$ and right children $X,Y$ the entry is
$|A\cap X||B\cap Y|-|A\cap Y||B\cap X|$. Its maximum signed sum,
with one sign per row and per column, is twice the deficit of
the tanglegram by counting leaf pairs at their lowest common
ancestors. Take a minimizer of this maximum, of value $B_*=2D(n)$.
For the lower bound assume $B_*\le2cn$.

For $1\le s,t\le n$ use maximal subtrees of size at most $s$ on
the left and at most $t$ on the right as frontier parts. Write
$Q_L(s,t)$ for the sum over left parts of the Euclidean norms
of their count vectors on the right parts. Define $Q_R(t,s)$
by interchanging sides, always writing the threshold of the side
being summed first. The sums decrease weakly in their first
argument by the triangle inequality.

Write $E_u(t)$ for the fair absolute expectation of a left row
restricted to right splits of size greater than $t$. By the split
lemma, telescoping below the left frontier gives

$$
\sum_{|u|\le s} E_u(t)\ge cn-1.415Q_L(s,t).
$$

Indeed the restricted entries are precisely the determinants on
the contracted right tree. Each leaf has potential $c$, and the
potential at the top of each part is at most 1.415 times its
Euclidean norm. The two transposed restricted expectations sum
to at most $B_*$, by disjoint sign optimization and flipping one
block as in #15547 (1). Thus for $m=\sqrt n\le s$,

$$
\sum_{m<|u|\le s} E_u(t)
\le1.415\big[Q_L(m,t)+Q_R(t,s)\big]. \tag{1}
$$

Here the left rows of size at most $m$ were counted against
columns above $t$, and right columns of size at most $t$ against
rows above $s$. The mismatch of $m$ and $s$ is intentional.

## 2. Excess mass

For a subtree of size $U$ and count vector $v$ on the opposite
frontier define its excess norm at density $p>0$ by

$$
R_p(v)=\|(v_i-pU)_+\|_2 .
$$

For children $a,b$ with sum $v$, at a left row $u$ I claim

$$
R_p(a)+R_p(b)-R_p(v)\le
2\sqrt{6/(pU)}\,E_u(t). \tag{2}
$$

Consider first $p\le1$. In the right tree contracted at threshold
$t$, stop a path at the first node of mass strictly below $pU$
or at a terminal vertex, whichever comes first. Here the mass
counts labels belonging to $u$. Let $V_i$ be these stopped masses
and $A_i$ the counts from the first child of $u$. Ignore zero
masses. Write $\lambda=|a|_1/U$, $z_i=A_i-\lambda V_i$.

On an edge of masses $N\to X>0$ the proportion belonging to
the first child changes by $\pm d_j/(NX)$ for the determinant
at the parent $j$. Summing along the path and multiplying by $V_i$
expresses $z_i$ in the restricted row $d$. Omit edges with empty
siblings, where the change is zero. At a given $i$ the sum of
absolute coefficients is at most one, since
$1/(NX)\le1/X-1/N$. At a given $j$ it is at most $2/(pU)$,
since each child contributes at most $1/N$ and **the parent**
has mass at least $pU$. Weighted Cauchy-Schwarz along each path
and summation give

$$
\|z\|_2\le\sqrt{2/(pU)}\|d\|_2
\le\sqrt{6/(pU)}E_u(t).
$$

The second inequality follows by interpolation using the fourth
moment bound $3\|d\|_2^4$ for a fair sign sum.

The parent excess norm is unchanged by stopping: every early
stop has mass below the cutoff. For a child the stopped excess
norm can only be larger, since the sum of the positive excesses
inside a group is at most the positive excess of its sum at the
same cutoff. At the stopped nodes use

$$
(A_i-p\lambda U)_+\le\lambda(V_i-pU)_++|z_i|
$$

and its complement. The triangle inequality proves (2). For
$p>1$ all excess norms vanish.

## 3. Closing the estimates

Put $t_i=\min(n,2^i m)$ for $0\le i\le L=\lceil\log_2 m\rceil$,
and suppose $n\ge2$. Define

$$
A_i=\frac{\max(Q_L(m,t_i),Q_R(m,t_i))}{\sqrt{nt_i}},
\qquad S=\sum_{i=1}^L A_i .
$$

Fix $i$ and take $p=x^2t_i/n$ with $x\ge1$. The root has no
excess. At a frontier part of size $U$ the norm of the clipped
entries $\min(v_j,pU)$ is at most $\sqrt p\,U$, since their
squared sum is at most $pU^2$. Their total contribution is at
most $x\sqrt{nt_i}$. Telescope (2) down to threshold $m$,
grouping rows in bands $(t_j,t_{j+1}]$. For each band use (1)
at $s=t_{j+1},t=t_i$ and monotonicity
$Q_R(t_i,t_{j+1})\le Q_R(m,t_{j+1})$. The same reasoning
applies in the opposite direction. Since $2\sqrt6\cdot1.415<7$,

$$
A_i\le x+\frac7x\sum_{j=0}^{L-1}
\left(\sqrt{\frac n{t_it_j}}A_i+
\frac{\sqrt n}{t_i}\sqrt{\frac{t_{j+1}}{t_j}} A_{j+1}\right)
\le x+\frac{24}x A_i+\frac{10}x\frac m{t_i}S .
$$

Here $7/(1-1/\sqrt2)<24$. Take $x=100+\sqrt{24mS/t_i}$;
the inequality gives $A_i\le2x\le200+10\sqrt{mS/t_i}$.
Summing from one through $L$, including the truncated last band,
gives $S\le200L+35\sqrt S$. Hence $A_0=O(\sqrt L)$.
Using both potential estimates at $s=t=m$ proves the first bound.

## 4. A saving on powers of two

Use the prefix matching construction of #294, also recalled in
#15547 §6. For clarity, if $n=2^d$, prescribe arbitrary bits
$h(P,Q)$ for prefix pairs with lengths summing to $d-1$. For
each left string $x$, generate its right string $y$ by

$$
y_{r+1}=x_{d-r}\ \mathrm{XOR}\ h(x_{1:d-r-1},y_{1:r}),
\qquad 0\le r<d .
$$

Prefix pairs of total length $d$ specify one match by solving
backwards. Thus determinant blocks are zero except at depth
sums $d-1$, where they are arbitrary sign matrices with entries
$(-1)^h$. Their optimizations are independent. Each has sizes
$u,v$ with $uv=n/2$, writing $u\le v$. Each size occurs twice
except a square block occurs once. Since the deficit is half
the score, use weight one for a pair and half for a square.

The optimum of a block is at least $vw(u)$ by random row signs.
Write $a=\sqrt{2/\pi}$, $b=1$ for even $d$ and $b=\sqrt2$ for
odd $d$, and $\epsilon=0,1$ respectively. The included smaller
dimensions are $u_j=b\sqrt n\,2^{-j}$, $j=1,2,\ldots$ down to
one. The square, if present, is at $j=1$. Compared with
$cn=\sum_{u=1,2,4,\ldots}n w(u)/(2u)$, the weighted baseline
$vw(u)$ leaves a saving, divided by $n^{3/4}$, tending to

$$
T=\frac{a}{(2-\sqrt2)\sqrt b}+
\epsilon\,\frac a4\sqrt{2/b}.
$$

Indeed the missing tail starts at $b\sqrt n$, and half the
square term is missing for odd $d$. Use $w(u)/\sqrt u\to a$
and geometric domination. This already bounds the possible
saving in the prefix family by $O(n^{3/4})$.

For $j=1,2,3$ repeat a Walsh matrix of order $u$ horizontally
($u$ divides $v$). Orthogonality gives optimum at most $v\sqrt u$.
The normalized excess over the baseline has upper limit at most

$$
W=\frac{1-a}{2\sqrt b}
\left(\sum_{j=1}^3 2^{j/2}-\epsilon\frac{\sqrt2}{2}\right).
$$

For the remaining blocks choose independent fair entries. For
fixed row signs the optimized score is a sum of $v$ independent
copies of $|S_u|$, where $S_u$ is a sum of $u$ fair signs. Write
$Z_u=(|S_u|-w(u))/\sqrt u$. Summing exponential moments over
the $2^u$ choices bounds the expected excess by

$$
\frac{\sqrt u}q\big[u\log2+v\log\mathbb E e^{qZ_u}\big]
\quad(q>0).
$$

At each fixed $j\ge4$ take $q=2\sqrt{u\log2/v}$, constant along
the parity subsequence and at most $0.21$. By the central limit
theorem and uniform integrability (use
$\mathbb E e^{2q|S_u|/\sqrt u}\le2e^{2q^2}$), the log moment
tends to

$$
q^2/2-aq+\log(2\Phi(q))\le q^2/4,
$$

where $\Phi$ is the standard normal distribution function.
Indeed $2\Phi(q)\le1+aq$ and $\log(1+x)\le x-x^2/(2(1+x))$
for $x\ge0$, with $a^2/(2(1+0.21a))>1/4$. Thus the limiting
normalized excess is at most
$\sqrt{b\,2^{-j}\log2/2}$. For domination, revealing the $u$
signs gives martingale differences of conditional range length
at most two for $|S_u|$, so Hoeffding's lemma gives
$\log\mathbb E e^{qZ_u}\le q^2/2$. This bounds the normalized
excess by a constant times $2^{-j/2}$ even near the final block.
Extend by zero for absent levels and sum to get upper limit

$$
R=\frac{\sqrt{b\log2/32}}{1-1/\sqrt2}.
$$

Some choice attains at most the expected total. For even $d$,
$T>1.362$ and $W+R<1.134$; for odd $d$, $T>1.382$ and
$W+R<1.069$ (e.g. use $3.14159<\pi<3.14160$ and
$0.69314<\log2<0.69315$). Hence the saving exceeds
$0.22n^{3/4}$ eventually in both cases.

Developed by @mv2sa with opencode, gpt-6.3-astra. Builds on
#294 and #15547, using #15604, #15605 and #15606.
This is a mathematical note for review.
