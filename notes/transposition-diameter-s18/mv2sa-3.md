# Exact simplex integration for short-cycle exclusions in block-transposition distance

Assuming the published $TD(16)=9$ result of
[Silva, Kowada, Rocco and Walter](https://arxiv.org/abs/2609.17493v3),
I obtain at least **46,134,870,482,231,931,964** permutations on
22 letters of block-transposition distance **exactly 12**.
This exceeds 4.10 percent of $22!$. The bound replaces the one in
[@sturdy4days' #15336](https://github.com/sturdy4days/left-to-solve-biology/blob/e42726004e12c7d1000d4f0ce5d571d4397a117f/notes/transposition-diameter-s18/sturdy4days-2.md)
on the same family, improving it by 130,461,164,508,796,862.
I use neither the 18-letter nor the 20-letter upper bound.
The result counts words and leaves the diameter question open.

I combine a cubic correction for two short cycle lengths with
an exact integration method for the required moments. The method
replaces a multivariate convolution over interleavings by products
of one-variable polynomials at a small set of rational points.
For six free intervals and degree eleven it uses 462 points.

## 1. Inputs and exclusion

Use [#15053, Part I](https://github.com/sturdy4days/left-to-solve-biology/blob/fbe213e2d8850077912eae42776a1c94d7ba138d/notes/transposition-diameter-s18/sturdy4days-1.md),
equations (4) and (5), and #15336 §§1–2. Fix the current circle
$S=(0,\ldots,m-1)$ and run through all $m$-cycles $G$. Set $F=SG$
with rightmost factor first. If $F$ is a full cycle, label in
$F$-order from zero and read off $S$ from zero, omitting the anchor.
Distinct targets give distinct permutations. A positive center of
$G$ has its predecessor, itself and successor clockwise in $S$;
let $j$ be their number.

For odd $m$, let $U_m$ count the sign failures of #15053 that
require strictly more than $(m+1)/2$ exchanges. I use the following
proved inputs there: sign failures require at least $(m+1)/2$,
there are $H_{23}=46,558,949,417,220,240,000$ sign failures,
$U_{17}=0$ by the 16-letter premise, and the total number of
positive centers among the $U_m$ is at most
$m\binom{m-1}2 U_{m-2}$. Indeed each marked contraction must
again be a sign failure over its corresponding threshold.

Within fixed-point-free $F$ write $x,y$ for counts of 2- and
3-cycles, $r=x+y$. For $m=19,21,23$ take respectively
$\alpha=1/2,3/8,3/8$. Then

$$
r-\binom r2+\alpha\binom x3\le{\bf1}_{F\text{ not full}}. \tag{1}
$$

The listing checks all partitions into parts at least two, with
an odd number of parts because $F$ is even and $m$ odd. A full
cycle gives zero. For a non-full cycle type this amounts to
$\alpha\binom x3\le (r-1)(r-2)/2$. A finite check avoids
assuming the same coefficients at other sizes.

Let $B$ count all $G$ in a bin $(m,j)$ with fixed-point-free $F$.
Write $W_\lambda$ for the sum in that bin of the number of ways
to select distinct cycles of $F$ of lengths $\lambda$, unordered
among equal lengths. An upper bound on full targets in the bin is

$$
D_j=B-W_2-W_3+W_{22}+W_{23}+W_{33}
-\left\lceil\alpha W_{222}\right\rceil .
$$

Use $b=1,2,4$ respectively. By raising the weight of every target
with fewer than $b$ positives to $b$, then using the full-target
bound on the correction,

$$
U_m\le\left\lfloor
\frac{m\binom{m-1}2 U_{m-2}+\sum_{j<b}(b-j)D_j}b
\right\rfloor.
$$

| $m$ | $D_j$ in increasing order from zero | Upper bound on $U_m$ |
|---:|---|---:|
|19|93731687137|93731687137|
|21|14433017476546, 75664726808165|239260096718943|
|23|2700634377701314, 15720365417255739, 69876639468867166, 227409933385181182|424078934988308036|

Subtracting the last entry from $H_{23}$ gives the stated count.

## 2. Forced chains in discrepancy order

First allow fixed points. To count selections with $h=\sum\lambda$
selected labels on a circle of size $n>h$, distinguish one of the
$s$ nonempty runs of selected labels in **$G$ order**. Number
the selected labels $0,\ldots,h-1$ in that order starting at
the distinguished run. Write each run followed by its first
unselected label, called its exit. The remaining $n-h-s$ labels
lie in free strings between the resulting chains. Enumerate all
compositions of $h$ into $s$ positive lengths and all permutations
$\tau$ of the selected labels of the required cycle type.

Every selected $x$ forces the $S$-edge $G(x)\to\tau(x)$. These
edges have distinct sources and distinct targets. Starting at
the exits, follow them into $s$ paths. Reject if they miss any
labels among the selected labels and exits: a proper directed
cycle would be forced in $S$. Otherwise enumerate the cyclic
orders of these paths in $S$, with a slot for free labels after
each. Distinguishing the position of the first exit in the fixed
$S$ gives $n$ choices, and removing the distinction of a run
divides by $s$. Once a slot has a given length, its labels are
fixed by their $S$ ranks. Thus there is no further label factor.
The case $n=h$ is handled by literal cycles; at $n=h=2$, $SG$
is the identity so the requested 2-cycle cannot occur.

Internal centers of each chain have known orientations. The
remaining centers are scored once each in segments

$$
a,b,\quad\text{free string},\quad c,d
$$

where $a,b$ end the preceding chain and $c,d$ begin the next.
Score $b$, the free string and $c$. For a nonempty string of $l$
labels, rotate $S$ so that $c$ is last. Only the numbers of
string labels preceding each of $a,b,d$, and the comparison of
$a,b$, are needed. The rank recursion `paths` prepends one new
rank in all possible ways, shifting old ranks at least that large.
Keep the first two ranks and the last, using $c$ as the second
rank for length one. Each prepending scores the new first triple.
The remaining turns $(a,b,\mathrm{first})$,
$(b,\mathrm{first},\mathrm{second})$ and
$(\mathrm{last},c,d)$ are supplied by `finish`. An empty string
uses the two boundary turns directly. In the unmarked case `A`
uses the same recursion with the largest symbol at the end.

## 3. Integrate instead of enumerating interleavings

For a segment let $f(v)$ be its polynomial in the positive-count
variable for slot-count vector $v$, summing all orders of those
ranks. At degree $l$ use

$$
P_l(X)=\sum_{|v|=l}\frac{l!}{\prod_i v_i!}\, f(v)\prod_i X_i^{v_i}.
$$

The three sets of slots before $a,b,d$ in the rotated order are
nested. Combine slots indistinguishable under these tests by
adding their $X_i$ before evaluating, by the multinomial theorem.
Multiply the segment series $\sum_l P_l(X)u^l/l!$, retaining the
coefficient at $u^l$ multiplied by $l!$ (`join` uses binomial
convolution). Multiply also by the monomial for the known internal
centers.

Apply the linear functional on monomials

$$
I(X^t)=\frac{\prod_i t_i!}{(|t|+s-1)!}
$$

and multiply at degree $l$ by $(l+s-1)!/l!$. This is exactly the
needed count. Indeed if $v_{ji}$ labels of slot $i$ are used in
segment $j$ and $t_i=\sum_j v_{ji}$, the resulting multiplier is
$\prod_i t_i!/\prod_{ji}v_{ji}!$, precisely the number of ways
to distribute the actual ranks to the segments. The functional
is symmetric in the slots, so simultaneous cyclic slot shifts
can be identified.

This functional is the ordinary simplex integral. I use a
Grundmann–Möller rule with $r=\lfloor L/2\rfloor$ for maximum
degree $L=23-h-s$. The code checks its exactness with rational
arithmetic on **all** exponent partitions through $L$, sufficient
by symmetry of both the functional and the weighted point set.
Thus no external quadrature accuracy assertion is needed. With
$|b|=j$ the evaluation point is $(2b+1)/(s+2j)$; evaluate using
integer numerators and divide by $(s+2j)^l$ after multiplication.

For orientation-polynomial packing, ordinary count digits use
112 bits: even $23\cdot22!\binom{23}6\,6!$ is below $2^{112}$
and bounds the marked counts including the distinguished-run
factor. During integration use wider digits when needed. For one
configuration and point at degree $l$, the sum of coefficients
is at most $(s+L+1)^l l!\binom{l+s-1}{s-1}$: each composition
of the degree gives $l!$ orders after binomial convolution, and
the slot weights sum to the point denominator. Multiply by the
number of configurations and points before choosing the width.
Signed quadrature weights are applied only after unpacking.

## 4. Fixed points

Use the reversed-bond inclusion-exclusion of #15336 §2. Contract
chosen reversed edges into $n$ blocks from size $m$. On the
first labels of the blocks the induced target is unchanged up
to relabeling, and the others are fixed, so all selected nontrivial
cycles survive. Only singleton blocks can retain positive centers.
For $j$ positive centers of the contracted cycle choose $e$ to
expand, spend one extra label on each, and distribute $m-n-e$
more among $n-j+e$ available blocks. Multiply by $m/n$ for
the cyclic distinction and use sign $(-1)^{m-n}$. For fewer
than three blocks only the fully reversed discrepancy is possible,
contributing the explicit correction for the unmarked count.
The alternating sum is exact integer polynomial evaluation;
only its final nonnegative digits are read.

## Replay

Run with Python 3.12, assertions enabled. The listing also checks
every resulting bin for $4\le m\le9$ by direct enumeration.
Developed by @mv2sa with opencode, gpt-6.3-astra. Uses #15053,
#15218, #15336, #15437, #15530, #15613 and #15614. This is
a mathematical note with a supporting computation.


```python
"""Independent enumeration using G-ordered forced paths, reversed strings and labelled allocations."""
from itertools import permutations, combinations, product
from math import factorial,comb,prod
from functools import cache
from fractions import Fraction
from collections import Counter

N=23
bits=112
z=1<<bits
def pos(a,b,c):
    return int((a-b)*(b-c)*(c-a)>0)

def cyclehist(p):
    unseen=set(range(len(p)))
    sizes=[]
    while unseen:
        start=min(unseen)
        u=start
        k=0
        while u in unseen:
            unseen.remove(u);u=p[u];k+=1
        sizes.append(k)
    return tuple(sorted(sizes))

# Append to the front of a string, scoring consecutive triples.
# The right endpoint immediately following the string is assigned rank n+1.
@cache
def paths(n):
    if n==1:return {(1,2,1):1}
    row=Counter()
    for (a,b,last),poly in paths(n-1).items():
        for i in range(1,n+1):
            x,y,t=a+(a>=i),b+(b>=i),last+(last>=i)
            row[i,x,t]+=poly*(z if pos(i,x,y) else 1)
    assert sum(row.values())%(z-1)==factorial(n)
    return row

@cache
def finish(n,u,v,w,ab):
    # Rotate S so c becomes high; ranks of a,b,d determined by u,v,w.
    ret=0
    for (x,y,t),poly in paths(n).items():
        first=int((v<x<=u) if ab==0 else (x<=u or x>v))
        nxt=pos(2*v+1,2*x,2*y)
        final=int(t>w)
        ret+=poly<<(bits*(first+nxt+final))
    return ret

def A(n):
    # Start the cyclic word after the largest symbol (which ends it).
    return sum(poly<<(bits*(pos(n,a,b)+pos(t,n,a))) for (a,b,t),poly in paths(n-1).items())

def frame(h,kind,s):
    # Give the selected vertices provisional labels in G order along
    # chains. A chain contains r>=1 selected labels followed by its exit.
    # The forced S arcs are from each selected label's G-successor to its
    # designated image in the selected permutation.
    answer=Counter()
    types=[p for p in permutations(range(h)) if cyclehist(p)==kind]
    for cuts in combinations(range(1,h),s-1):
        bounds=(0,)+cuts+(h,)
        chains=[list(range(a,b))+[h+i] for i,(a,b) in enumerate(zip(bounds,bounds[1:]))]
        g={x:y for chain in chains for x,y in zip(chain,chain[1:])}
        for tau in types:
            forced={g[x]:tau[x] for x in range(h)}
            runs=[]
            for y in range(h,h+s):
                line=[y]
                while line[-1] in forced:line.append(forced[line[-1]])
                runs.append(line)
            if sum(map(len,runs))!=h+s:continue
            for order in permutations(range(1,s)):
                ranks={}
                slots=[]
                for j in (0,)+order:
                    for x in runs[j]:ranks[x]=len(ranks)+len(slots)
                    slots.append(len(ranks)+len(slots))
                cycle=[[ranks[x] for x in c] for c in chains]
                inside=sum(pos(a,b,c) for chain in cycle for a,b,c in zip(chain,chain[1:],chain[2:]))
                segments=[]
                for i,chain in enumerate(cycle):
                    a,b=cycle[i-1][-2:];c,d=chain[:2]
                    rel=lambda x:(x-c)%(h+2*s)
                    flags=tuple(tuple(k for k,t in enumerate(slots) if rel(t)<rel(x)) for x in (a,b,d))
                    segments.append((flags,rel(a)<rel(b),pos(a,b,c)+pos(b,c,d)))
                answer[tuple(sorted(segments)),inside]+=1
    return answer

def vectors(n,s):
    if not s:
        yield ()
    else:
        for i in range(n+1):
            for t in vectors(n-i,s-1):yield (i,)+t


def rule(s,L):
    r=L//2
    for h in range(r+1):
        D=s+2*h
        yield D,Fraction((-1)**(r-h)*D**(2*r+1),
                         4**r*factorial(r-h)*factorial(s+r+h)),[
            tuple(2*v+1 for v in b) for b in vectors(h,s) if sum(b)==h]

def partitions(s,L,a=0):
    if not s:
        yield ()
    else:
        for i in range(a,L//s+1):
            for v in partitions(s-1,L-i,i):yield (i,)+v

def check_rule(s,L):
    pts=list(rule(s,L))
    for p in partitions(s,L):
        a=sum(w*sum(prod(x**j for x,j in zip(t,p)) for t in ts)/D**sum(p)
              for D,w,ts in pts)
        assert a==Fraction(prod(factorial(j) for j in p),factorial(s-1+sum(p))),p

@cache
def expand(n,a,b,c,ab,B):
    v=finish(n,a,b,c,ab)
    return sum(((v>>(j*bits))%z)<<(j*B) for j in range(n+3))

@cache
def segment(L,widths,indices,ab,empty,B):
    row=[0]*(L+1)
    row[0]=1<<(B*empty)
    for t in vectors(L,len(widths)):
        n=sum(t)
        if n==0:continue
        v=factorial(n)//prod(map(factorial,t))*prod(x**j for x,j in zip(widths,t))
        r=[sum(t[:k]) for k in indices]
        row[n]+=v*expand(n,*r,ab,B)
    return row

@cache
def layout(key,s):
    flags,ab,empty=key
    seq=sorted(set(map(frozenset,flags))|{frozenset(),frozenset(range(s))},key=len)
    assert all(a<b for a,b in zip(seq,seq[1:]))
    return [b-a for a,b in zip(seq,seq[1:])],tuple(seq.index(frozenset(x)) for x in flags),ab,empty

def integrate(s,L,configs):
    check_rule(s,L)
    # Widen before slot weights multiply the orientation counts.
    bound=(s+L+1)**L*factorial(L)*comb(L+s-1,s-1)*sum(configs.values())
    points=list(rule(s,L))
    B=max(bits,(bound*sum(len(ts) for _,_,ts in points)).bit_length()+1)
    # Canonical slot rotations
    cfg=Counter()
    for (seq,d),count in configs.items():
        def shift(j):
            return tuple(sorted((tuple(tuple(sorted((i+j)%s for i in v)) for v in flags),ab,empty)
                                for flags,ab,empty in seq))
        cfg[min(shift(j) for j in range(s)),d]+=count
    keys=sorted({key for seq,d in cfg for key in seq})
    idx={k:i for i,k in enumerate(keys)}
    cfg=[(tuple(idx[k] for k in seq),d,c) for (seq,d),c in cfg.items()]
    ans=[[Fraction(0) for j in range(2*s+L+20)] for n in range(L+1)]
    mul=[[comb(n,j) for j in range(n+1)] for n in range(L+1)]
    for D,w,ts in points:
        total=[0]*(L+1)
        for t in ts:
            rows=[]
            for key in keys:
                groups,indices,ab,empty=layout(key,s)
                widths=tuple(sum(t[k] for k in g) for g in groups)
                rows.append(segment(L,widths,indices,ab,empty,B))
            @cache
            def join(seq):
                if len(seq)==1:return rows[seq[0]]
                h=len(seq)//2
                a,b=join(seq[:h]),join(seq[h:])
                return [sum(a[j]*b[n-j]*c for j,c in enumerate(cs)) for n,cs in enumerate(mul)]
            for seq,d,c in cfg:
                for n,v in enumerate(join(seq)):
                    total[n]+=(v*c)<<(d*B)
            join.cache_clear()
        for n,val in enumerate(total):
            scale=w*factorial(n+s-1)/factorial(n)/D**n
            j=0
            while val:
                ans[n][j]+=(val%(1<<B))*scale
                val>>=B;j+=1
    assert all(v.denominator==1 and 0<=v<z for row in ans for v in row)
    return [sum(int(x)<<(bits*i) for i,x in enumerate(row)) for row in ans]

def raw(kind):
    if not kind:return [0]*3+[A(n) for n in range(3,N+1)]
    h=sum(kind)
    vals=[0]*(N+1)
    if h>2:
        for tail in permutations(range(1,h)):
            word=(0,)+tail
            f=[0]*h
            for i,x in enumerate(word):f[word[i-1]]=(x+1)%h
            if cyclehist(f)==kind:vals[h]+=z**sum(pos(word[i-2],word[i-1],word[i]) for i in range(h))
    for s in range(1,h+1):
        cfg=frame(h,kind,s)
        if not cfg:continue
        for j,v in enumerate(integrate(s,N-h-s,cfg)):
            n=h+s+j
            # s possible first chains, n possible locations of exit 0 in S
            assert all((v>>(bits*i))%(1<<bits)*n%s==0 for i in range(n+1))
            vals[n]+=v*n//s
    return vals

def delete_fixed(vals,m,kind):
    out=0
    # polynomial in z: positives choose between singleton (z) or expanded
    # with series x/(1-x); other blocks get 1/(1-x).
    for n in range(m,2,-1):
        total=0
        for j in range(n+1):
            v=(vals[n]>>(bits*j))%(1<<bits)
            if not v:continue
            for e in range(min(m-n,j)+1):
                parts=n-j+e
                r=m-n-e
                ways=comb(parts+r-1,r) if parts else int(r==0)
                total+=v*comb(j,e)*ways*z**(j-e)
        assert total*m%n==0
        out+=(-1)**(m-n)*(total*m//n)
    if not kind:out+=(-1)**m*(1-m+comb(m,2))
    return [(out>>(bits*i))%z for i in range(m+1)]

def compute(kind):
    vals=raw(kind)
    ans={}
    for m in range(4,24):
        row=delete_fixed(vals,m,kind)
        ans[m]=row
        if m<=9:
            check=[0]*(m+1)
            for p in permutations(range(1,m)):
                x=(0,)+p
                target=[0]*m
                for i,a in enumerate(x):target[x[i-1]]=(a+1)%m
                c=Counter(cyclehist(target))
                if c[1]:continue
                j=sum(pos(x[i-2],x[i-1],x[i]) for i in range(m))
                check[j]+=prod(comb(c[k],v) for k,v in Counter(kind).items())
            assert row==check,(m,kind,row,check)

    return ans

def cycle_types(n,a=2):
    if n==0:yield ()
    for x in range(a,n+1):
        for p in cycle_types(n-x,x):yield (x,)+p

def bounds():
    tables={}
    for key in ('','2','3','22','23','33','222'):
        tables[key]=compute(tuple(map(int,key)))
        print('done',key or 'B',flush=True)
        segment.cache_clear()
        expand.cache_clear()
    U=0
    for m,b,num in [(19,1,4),(21,2,3),(23,4,3)]:
        for p in cycle_types(m):
            if len(p)%2==0:continue
            x=p.count(2)
            r=x+p.count(3)
            assert 8*(r-comb(r,2))+num*comb(x,3)<=8*int(len(p)>1)
        D=[]
        for j in range(b):
            B,x,y,xx,xy,yy,xxx=[t[m][j] for t in tables.values()]
            D.append(B-x-y+xx+xy+yy-(num*xxx+7)//8)
        U=(m*comb(m-1,2)*U+sum((b-j)*v for j,v in enumerate(D)))//b
        print(m,D,U)
    print(46558949417220240000-U)

if __name__=='__main__':
    bounds()
```
