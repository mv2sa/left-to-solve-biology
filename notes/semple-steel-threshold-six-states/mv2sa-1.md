# Balanced layers fail at 36 leaves, but optimal indexed protection survives

@mv2sa with opencode (gpt-6.3-astra), 19 December 2026.

I get the equality case $n=3r$ of the indexed problem through
$r=12$, and at **every capacity** when each core has at most
fourteen vertices. The two earlier limits here were eleven and
eight, respectively. My main reductions are a padding argument
that removes the incoming-arm parameter, a three-inequality
assignment test, and a polygon interval calculation that checks
all losses without enumerating rival trees.

## Statement and inputs

On an unrooted binary tree $T$ with $n\ge4$ distinctly labelled
leaves, a character partitions the labels into at most $r$ states.
It is convex if the state hulls are vertex-disjoint. An indexed
list has order $t$ if it is convex on $T$ and any different
phylogenetic tree on the same leaves (internal degrees at least
three) fails convexity in at least $t$ positions. Repeated
positions count separately. Write $H$ for the tree induced by the
internal vertices, $m=n-3$ for its edge count and $q=r-1$.
A core is a component induced by the vertices of degree three in $H$.

**Theorem.** For all integers $t,r\ge2$ and $n\le3r$, if either
$n\le36$ or every core has at most fourteen vertices, the exact
minimum length on $T$ is
$$
\max\{t\Delta(H),\lceil tm/q\rceil\}.
$$
In particular this proves the indexed boundary case for all
trees at $r=12$. It does not establish a threshold for
all larger $n$, or change the ordinary order-one result.

This is a computational extension of
[@magnusbjorklof #15095](https://github.com/magnusbjorklof/left-to-solve-biology/blob/0b4c98f4140eabb644a47fae810e448380b5722d/notes/semple-steel-threshold-six-states/magnusbjorklof-1.md)
using the polygon of
[@sturdy4days #15391](https://github.com/sturdy4days/left-to-solve-biology/blob/b17616d4495086aa6a29d7b38b9e584c803dfced/notes/semple-steel-threshold-six-states/sturdy4days-1.md).
The latter covers strict $n<3r$ without a core restriction. The
indexed problem is from [Darby Bailey #13164](https://github.com/darbybailey/left-to-solve-biology/blob/dbb9dca102a05debbe8174f6d84f97eff47e7ced/notes/semple-steel-threshold-six-states/darbybailey-1.md).
See also #15073–74, #15161, #15476, #15634, #15636–37, #15647,
#15657, #15658 and #15662.
The ordinary result is credited to @npnelson, [PR 525](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/525).

## Local criterion

I use the lower bound, path case and local criterion proved in
#15391, “From the whole tree to terminal trees.” In brief, contracting
an internal edge needs at least $t$ witnesses distinguishing its
ends. Each character distinguishes a matching of at most $q$ edges,
giving both bounds. On a path, distribute consecutive groups of
$t$ cuts per edge cyclically over the stated number of positions.
For $\Delta(H)=3$ it suffices to give $t$ proper three-edge
colorings of $H$ (layers), with each color used at most $q$
times per layer, satisfying the following test. Replace the outgoing
edges of each core by edges to separate terminals, leaving a
binary tree on $k+2$ terminals for a core of size $k$. Each layer
gives three positions, cutting one color per position and taking
the terminal sets of the remaining components. The test requires
order $t$ on **each** such terminal tree.

Indeed every edge remains covered after fewer than $t$ losses.
Represent each terminal by a leaf attached at its outside endpoint.
The surviving positions force each restricted topology. Its branch
points in a binary rival give images of core vertices in every
corresponding surviving state hull: the two uncut directions lead
to representatives in that state. Outside the cores take the
neighbor of an attached leaf, using that every full-tree state has
at least two leaves. These images are distinct by edge coverage,
so exhaust the internal vertices. A third vertex off any edge
differs from its two endpoints in a position cutting the first edge
towards it and leaving the given edge intact. Thus its image cannot
lie between theirs. This recovers adjacency and the state tuples
also force every leaf neighbor. Nonbinary rivals would have distinct
binary refinements preserving convexity. It suffices to solve $t=2,3$
separately, since orders add under concatenation.

## Removing the root from the load check

Call loads balanced if the three counts in a layer differ by at
most one. For a rooted branch including its incoming stem, maintain
the following in each layer, with $s$ its number of edges:

* loads are balanced;
* if $s=1\bmod 3$, the stem has the extra occurrence;
* if $s=2\bmod 3$, the least frequent color differs from the stem.

This strengthens the stem condition used in #15095. At a vertex
with zero children the profile is immediate. With one child, if
the child's size is zero modulo three, choose any stem color other
than the child's stem. For residue one choose a different color,
and for residue two choose the short color. Color names may be
permuted independently in each layer of an arm. This preserves
the local order on every core entirely below it.

At a fork take the entire core. Its $k-1$ internal edges are
colored directly. Each outgoing arm of size $s$ and stem color
$c$ contributes a constant vector plus one of
$$
s\equiv 1:\ e_c,\qquad
s\equiv 2:\ -e_j\quad(j\ne c),\qquad
s\equiv 0:\ 0\pmod{\text{constant vectors}}.
$$
Here $e_i$ is a unit vector. Both choices for residue two are
available by permuting the two other colors. These choices affect
no local test. Equivalently, represent an arm by a path of length
$1,2,3$ respectively, using distinct colors on the path; omitted
triples contribute one to each color. For length three we require
three distinct colors, even though properness alone needs fewer.

**Padding.** For the incoming stem use a hypothetical arm directed
away from the core, containing the stem followed by zero, one or
two extra edges, chosen to make the total divisible by three.
Seek exactly equal loads. Removing no edges gives equality; removing
one makes its color short, which differs from the stem. Removing
two leaves the extra occurrence on the stem. Thus the same
unrooted calculation works at every incoming edge. In particular
we may permute the two arms at a common vertex even when one was
originally the incoming stem. A single-vertex core has trivial
local order (only one three-terminal tree); equal loads on the
three paths of total divisible by three follow by inspection: the possible sorted lengths are
$111,123,222,333$. For $123$ give the two-edge arm the colors
other than the single-edge color; for $222$ rotate the missing
color cyclically.

For $k\le14$ the check below takes all digit words $d_i=0,1,2$
on the $k+2$ arms for which
$$
M=2k+1+\sum d_i\equiv0\pmod3.
$$
The arm lengths are $1+d_i$. This completes branch induction for
arbitrarily large trees with these core sizes by rooting $H$ at
a degree-one vertex. In a whole tree the balanced load ceiling
is $\lceil m/3\rceil\le q$.

For $m\le33$ there are at most sixteen degree-three vertices:
if their number is $b$ there are $b+2$ degree-one vertices, so
$m\ge2b+1$. At most one core is larger than fourteen. Take it
as central, using the branch induction for every arm. To round
$m$ up to a multiple of three, extend a pendant edge of $H$
by at most two edges, creating no new fork. Equivalently apply
the one-child rule to an artificial extension **at a leaf end**
by first enlarging the tree there and then running the arm
induction anew. Restricting the edge colorings back only decreases
loads and leaves the terminal tests unchanged. The padded total
is at most $33$ and at most $3q$. Removing complete triples in
the arms now gives $M\le33$. At $k=15$ I check even the larger
budget $M\le39$. At $k=16$ necessarily $m=33$, all arms have
one edge and no padding is needed. This case uses general
matching cuts as explained below.

## The assignment inequalities

Fix one proper layer on the terminal tree. Let $f$ count one-edge
arms and $h$ two-edge arms. Start each color with a common load
$k+2-f$, one from each arm of length two or three. Add its count
$p_i$ of internal edges and $a_i$ of one-edge arms of that color.
The amount still to subtract is
$$
D_i=p_i+a_i+(k+2-f)-M/3 .
$$
Each two-edge arm can subtract one from either color except its
first. If $b_i$ arms of length two can subtract from $i$, the
necessary and sufficient conditions are
$$
0\le D_i\le b_i\quad(i=0,1,2).
$$
Indeed $\sum D_i=h$. Match $D_i$ requests of each color to arms
allowing that color. A set involving two colors reaches every
arm and the single-color conditions are exactly the remaining
Hall inequalities.

## Interval proof of order

Cutting one color leaves terminal pairs and singletons: internal
vertices have degree two in the remaining forest. A position fails
on a binary rival iff some edge separates the ends of two of its
pairs, since two intersecting pair paths with distinct ends must
share an edge. With fewer failures than layers, some layer is
fully satisfied. Try each possible full layer in turn.

Its pairs form a cycle, as in the polygon argument of #15391;
the code also checks the cycle directly for every full layer
used. Each terminal belongs to two pairs, and the walk visits
every terminal. On each rival split the number of straddling
cycle edges is positive and even, and at most three since each
color contributes at most one. Thus it is two. Root at terminal
zero; every cluster away from it is a linear interval in the
remaining cycle order.

For each interval store its feasible joins into two consecutive
subintervals, skipping intervals violating the full layer. Singletons
share a base record. Mark an interval `own` if it is a target
cluster, including the full remaining interval and singletons.
For a pair of layers, consider the three choices of one deletion
outside the full layer. For three layers, consider the fifteen
choices of two such deletions. Smaller deletion sets can be
extended. Each choice has its own bit. At an interval keep:

* `live`: some hierarchy on it respects all survivors;
* `alt`: such a hierarchy uses a cluster absent from the target.

For each join intersect the two live masks. For alternatives
also intersect that result with the union of the two alternative
masks. Take unions over joins, and require that the failures at
this split are among the deleted positions. At a non-target
interval every live hierarchy is alternative. The final live mask
must be full, and the alternative mask empty, since a different
binary tree necessarily has a new cluster. This checks all rivals
simultaneously without constructing their lists.

## Coverage and reproduction

Grow subcubic trees by adding one leaf at every vertex of degree
below three, identifying shapes by the minimum over roots of
sorted balanced-parenthesis encodings. Removing a leaf proves
coverage; the encodings recover the rooted tree. Vertices are
numbered in growth order. At vertex zero fix three colors in
order. At other vertices one bit chooses the order on the two
outgoing edges. The odd affine permutation merely changes search
order. The search seeks a triple whose first two layers already
pass the pair test. An unsuccessful search aborts.

The words are split in halves without separating sibling terminal
arms. Sort digits within those pairs and group halves by digit sum.
For a fixed prefix and suffix sum, one bit stands for each suffix.
A successful triple removes only bits satisfying all three load
tests. The tests depend on the prefix only through $(a_i,b_i)$
for that layer and the total. Each count is below 32, so packing
as $a_i+64b_i$ and caching the three packed values in base 2048
is injective. The suffix sum and $M/3$ are also in the cache key.
No subproblem is omitted on the basis of the heuristic search.

## Why a different check is needed at sixteen

Take core vertices $0,\ldots,15$ with parents of $1,\ldots,15$
in order

```
0 0 0 1 1 2 2 3 4 4 5 8 8 11 11
```

Complete each to degree three with terminal edges, and attach
two labelled leaves at each terminal. Then $n=36$. At $r=12$
each color in a proper layer must occur exactly eleven times.
Equivalently each color occurs five times internally in the core:
each internal edge consumes two of its sixteen incidences and
each terminal edge one.

**No two such layers have order two.** The check `negative`
enumerates all $2^{15}$ orders after fixing the colors at zero.
Of these, 16,384 have internal loads $(5,5,5)$. In the first
layer we can also fix the order at each of eight vertices with
two terminal children by permuting those children simultaneously
in the two layers. Such a swap changes only that one bit.
This leaves 64 first layers. Among their 1,048,576 ordered tests
with unrestricted balanced second layer, 3,840 pass with the
first layer full, and **none** pass in both directions. A rival
terminal tree lifts to a rival on the original labels by replacing
each terminal with its cherry. In each position the two leaves
have the same state; the replacement therefore preserves every
surviving convexity constraint. This is an obstruction to the
layer construction itself.

## General matching cuts at sixteen

Instead allow a $t$-element subset of $3t$ indexed positions
on each edge, requiring these subsets to partition the positions
at every fork. Each position is still a matching covering every
fork, and the local criterion above needs only these matching
and coverage properties and the local order. For example on the
obstruction, in the order of edges to vertices 1 through 15 and
then terminal edges in parent order, an order-two solution has
these masks (bit zero denotes the first position):

```
20 3 40 40 3 36 24 5 6 17 24 34 24 34 5
18 36 10 17 5 34 48 9 36 10 20 9 3 36 20 9 34 24
```

The second listing checks this example. For all 2,410 core
shapes on sixteen vertices the first listing uses `General`
for $t=2,3$. At each vertex choose disjoint masks for its
children from the positions remaining after the parent edge.
Reject until each load is eleven. Pseudorandom choices are
only a way to find witnesses. There is no sampling of shapes,
deletions or rival topologies in the verification.

Pairs are again determined by the matching cuts. There need
not be a full layer. Root at the last terminal and consider
all nonempty subsets of the other seventeen terminals. For
each position traverse subsets in Gray order, maintaining
the number of pairs straddling the split. Toggling a singleton
does nothing. Toggling a paired terminal adds one if its
partner was on the same side and subtracts one otherwise.
Record the positions with at least two straddling pairs.
Run the same `live` and `alt` recurrence as above with one bit
per deletion set (six or 36), now joining arbitrary disjoint
children with the given union. For a split mask $s$ the
numerically smaller child is at most $\lfloor s/2\rfloor$,
and both children are smaller than $s$. Thus increasing numeric
order suffices and `alt` at the full set must vanish. The
separate example check instead counts hierarchies capped at two,
one deletion at a time.

## Replay

Save the listings as `core.cpp` and `fix16.py`. Use GCC with
32-bit unsigned integers, 64-bit unsigned long long and assertions
enabled. OpenMP is optional. Commands:

```sh
g++ -std=c++17 -O3 -march=native -fopenmp core.cpp -o core
./core
OMP_NUM_THREADS=10 ./core 2 15 14 39
OMP_NUM_THREADS=10 ./core 16 16 14 39
python3 -I fix16.py
```

The first numeric run prints core size, shapes, reduced arm
words, successful triple searches and peak layer count. The
last run prints size, shapes, shape/order cases, total balanced
attempts and peak attempts. The no-argument run checks the
negative claim. Expected numeric rows:

```text
2 1 12 10 1
3 1 36 30 3
4 2 180 150 6
5 2 540 188 12
6 4 2700 986 26
7 6 11340 2998 47
8 11 54108 13115 61
9 18 242028 33143 85
10 37 1305396 167978 177
11 66 6289812 524451 318
12 135 34067628 2481057 326
13 265 179360244 7176969 749
14 552 992346876 37191701 632
15 1132 84926597 6381064 965
16 2410 4820 29006 136
```

```cpp
#ifdef NDEBUG
#error assertions required
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <functional>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>
using namespace std;
using U=unsigned long long;
using G=vector<vector<int>>;
string rooted(const G& g,int v,int p){
    vector<string> a;
    for(int w:g[v])if(w!=p)a.push_back(rooted(g,w,v));
    sort(a.begin(),a.end());
    string s="(";for(auto& t:a)s+=t;
    return s+")";
}
string canon(const G& g){
    string s="~";
    for(int i=0;i<int(g.size());i++)s=min(s,rooted(g,i,-1));
    return s;
}
using A=array<int,3>;
struct Word{unsigned f=0,h=0;};
struct Node{unsigned s;bool own;vector<array<int,2>> joins;};
struct Layer{
    A col{};
    unsigned tips[3]={};
    vector<array<unsigned,3>> pairs;
    vector<Node> dag;
    unordered_map<U,vector<U>> masks;
    bool ready=false;
};
struct Solver{
    int k,n,limit,left;
    vector<int> parent,tips;
    vector<array<int,2>> edges;
    vector<unsigned> desc;
    vector<Layer> ls;
    map<pair<int,int>,vector<unsigned char>> losses;
    unsigned mult,offset,total;
    unsigned allow[2][64]={};
    map<A,bool> tests;
    vector<vector<Word>> pref,suff;
    long long cases=0,steps=0;
    int pc(unsigned x){return __builtin_popcount(x);}
    void words(int a,int b,vector<vector<Word>>& dst,int d=0,Word w={}){
        if(a==b){dst[d].push_back(w);return;}
        int lo=0;
        if(a && tips[a]==tips[a-1])
            lo=(w.f>>(a-1)&1)?0:(w.h>>(a-1)&1)?1:2;
        for(int i=lo;i<=2 && i+d<=limit;i++)
            words(a+1,b,dst,d+i,{w.f|unsigned(i==0)<<a,w.h|unsigned(i==1)<<a});
    }
    void init(const G& g,int m){
        k=g.size();n=k+2;assert(k>=2 && k<=23);
        limit=min(2*n,m-(2*k+1));
        parent.resize(k,-1);
        desc.resize(k);
        for(int i=0;i<k;i++){
            int cnt=3-g[i].size();
            while(cnt--){
                desc[i]|=1u<<tips.size();
                tips.push_back(i);
            }
            for(int j:g[i])if(i<j){
                parent[j]=i;
                edges.push_back({i,j});
            }
        }
        for(int i=k-1;i;i--)desc[parent[i]]|=desc[i];
        assert(int(tips.size())==n && n<=30);
        for(int i=0;i<n;i++)edges.push_back({tips[i],i+k});
        left=n/2;
        if(tips[left]==tips[left-1])left++;
        pref.resize(limit+1);suff.resize(limit+1);
        words(0,left,pref);words(left,n,suff);
        // A permutation of all k-1 bit choices, consumed lazily.
        mt19937 rng(8311+k);
        mult=rng()|1;offset=rng();total=1u<<(k-1);
        for(int h=0;h<=1;h++){
            int b=0;
            for(unsigned z=0;z<(h?64u:8u);z++)if(pc(z)==h+1){
                for(unsigned f=0;f<64;f++)if(!(f&~z))allow[h][f]|=1u<<b;
                b++;
            }
            assert(b==(h?15:3));
        }
    }
    void add(){
        int z=(mult*unsigned(ls.size())+offset)&(total-1);
        ls.emplace_back();
        Layer& l=ls.back();
        vector<int> in(k+n,-1),cnt(k);
        for(auto [i,j]:edges){
            int c=i==0?cnt[i]++:(in[i]+1+(cnt[i]++^((z>>(i-1))&1)))%3;
            in[j]=c;
            if(j<k)l.col[c]++;
            else l.tips[c]|=1u<<(j-k);
        }
        for(int c=0;c<3;c++){
            vector<int> root(k+n);
            iota(root.begin(),root.end(),0);
            for(auto [i,j]:edges)if(in[j]!=c)root[j]=root[i];
            vector<unsigned> mem(k+n);
            for(int i=0;i<n;i++)mem[root[k+i]]|=1u<<i;
            for(unsigned x:mem)if(x){
                assert(pc(x)<=2);
                if(pc(x)==2)l.pairs.push_back({x,unsigned(c),0});
            }
        }
        assert(int(l.pairs.size())==n);
    }
    void prepare(int i){
        auto& l=ls[i];if(l.ready)return;l.ready=true;
        vector<vector<int>> adj(n);
        for(auto [x,c,d]:l.pairs){
            int u=__builtin_ctz(x),v=31-__builtin_clz(x);
            adj[u].push_back(v);adj[v].push_back(u);
        }
        vector<int> ord{0};
        for(int j=1;j<n;j++){
            auto& t=adj[ord.back()];assert(t.size()==2);
            ord.push_back(j>=2&&t[0]==ord[j-2]?t[1]:t[0]);
        }
        assert(int(set<int>(ord.begin(),ord.end()).size())==n);
        vector<vector<int>> id(n,vector<int>(n,-1));
        unsigned all=(1u<<n)-1;
        l.dag.push_back({0,true,{}});
        for(int a=n-1;a>=1;a--){
            unsigned s=0;
            for(int b=a;b<n;b++){
                s|=1u<<ord[b];
                if(a==b){id[a][b]=0;continue;}
                if(fail(l,s))continue;
                Node node{s,b-a==n-2,{}};
                for(int j=1;j<k;j++)
                    if((desc[j]&1?desc[j]^all:desc[j])==s)node.own=true;
                for(int j=a;j<b;j++){
                    int u=id[a][j],v=id[j+1][b];
                    if(u>=0&&v>=0)node.joins.push_back({u,v});
                }
                if(!node.joins.empty()){
                    id[a][b]=l.dag.size();
                    l.dag.push_back(move(node));
                }
            }
        }
        assert(id[1][n-1]==int(l.dag.size())-1);
        assert(count_if(l.dag.begin(),l.dag.end(),[](auto& t){return t.own;})==k+1);
    }
    unsigned fail(const Layer& l,unsigned s){
        unsigned once=0,bad=0;
        for(auto [p,c,d]:l.pairs)if((s&p) && (~s&p)){
            bad|=once&(1u<<c);
            once|=1u<<c;
        }
        return bad;
    }
    const vector<unsigned char>& loss(int i,int j){
        auto [it,fresh]=losses.try_emplace({i,j});
        if(fresh){
            prepare(i);
            for(auto& x:ls[i].dag)it->second.push_back(fail(ls[j],x.s));
        }
        return it->second;
    }
    bool good(int i,int j,int h=-1){
        if(j<h)swap(j,h);
        auto [it,fresh]=tests.try_emplace({i,j,h});
        if(!fresh)return it->second;
        auto& a=loss(i,j);
        auto& b=h<0?a:loss(i,h);
        auto& dag=ls[i].dag;
        unsigned live[512]={},alt[512]={};
        assert(dag.size()<=512);
        int triple=h>=0;
        live[0]=allow[triple][0];
        for(int r=1;r<int(dag.size());r++){
            unsigned can=0,diff=0;
            unsigned ok=allow[triple][a[r]|(triple?b[r]<<3:0)];
            if(!ok)continue;
            for(auto [v,w]:dag[r].joins){
                unsigned p=live[v]&live[w];
                can|=p;
                diff|=p&(alt[v]|alt[w]);
            }
            live[r]=can&ok;
            alt[r]=dag[r].own?diff&ok:live[r];
        }
        assert(live[dag.size()-1]==live[0]);
        return it->second=alt[dag.size()-1]==0;
    }
    A score(const Layer& l,Word w){
        A s;
        for(int i=0;i<3;i++){
            int a=pc(w.f&l.tips[i]),b=pc(w.h&~l.tips[i]);
            s[i]=a+64*b;
        }
        return s;
    }
    bool fits(const Layer& l,A a,A b,int q){
        int h=0;
        for(int i=0;i<3;i++)h+=(a[i]+b[i])/64;
        int f=(a[0]+a[1]+a[2]+b[0]+b[1]+b[2])%64;
        assert(h%2==0 && 3*q==k-1+f+2*(h/2)+3*(n-f-h/2));
        q-=n-f;
        for(int i=0;i<3;i++){
            int u=a[i]+b[i],d=l.col[i]+(u%64)-q;
            if(d<0||d>u/64)return false;
        }
        return true;
    }
    vector<U>& mask(int i,A a,int d,int q){
        auto& l=ls[i];
        U key=d*64+q;
        for(int x:a)key=key*2048+x;
        auto [it,fresh]=l.masks.try_emplace(key);
        auto& v=it->second;
        if(fresh){
            auto& w=suff[d];v.resize((w.size()+63)/64);
            for(int j=0;j<int(w.size());j++)if(fits(l,a,score(l,w[j]),q))
                v[j/64]|=1ull<<(j%64);
        }
        return v;
    }
    void run(){
        for(int d=0;d<=limit;d++)if(!suff[d].empty()){
            for(int e=0;e+d<=limit;e++)if((2*k+1+e+d)%3==0){
                int q=(2*k+1+e+d)/3;
                for(auto w:pref[e]){
                    int sz=suff[d].size();cases+=sz;
                    vector<U> todo((sz+63)/64,~0ull);
                    if(sz%64)todo.back()=(1ull<<(sz%64))-1;
                    for(int t=0;t<int(todo.size());t++)while(todo[t]){
                        int pos=64*t+__builtin_ctzll(todo[t]);
                        Word y=suff[d][pos];
                        vector<int> ids;
                        A found{-1,-1,-1};
                        for(int i=0;i<int(total)&&found[0]<0;i++){
                            if(i==int(ls.size()))add();
                            if(!fits(ls[i],score(ls[i],w),score(ls[i],y),q))continue;
                            ids.push_back(i);
                            for(int j:ids){
                                if(!good(i,j)||!good(j,i))continue;
                                for(int h:ids)if(good(h,i,j)&&good(i,h,j)&&good(j,i,h)){
                                    found={i,j,h};break;
                                }
                                if(found[0]>=0)break;
                            }
                            if(found[0]<0)for(int j:ids){
                                for(int h:ids){
                                    if(h>j)break;
                                    if(good(h,j)&&good(j,h)&&good(h,i,j)&&good(i,h,j)&&good(j,i,h)){
                                        found={j,h,i};break;
                                    }
                                }
                                if(found[0]>=0)break;
                            }
                        }
                        if(found[0]<0){
                            fprintf(stderr,"no triple k=%d f=%u h=%u ids=%zu\n",k,w.f|y.f,w.h|y.h,ids.size());
                            for(int j:parent)fprintf(stderr,"%d,",j);
                            abort();
                        }
                        vector<U>* m[3];
                        for(int j=0;j<3;j++)m[j]=&mask(found[j],score(ls[found[j]],w),d,q);
                        for(int j=t;j<int(todo.size());j++)todo[j]&=~((*m[0])[j]&(*m[1])[j]&(*m[2])[j]);
                        assert(!(todo[t]>>(pos%64)&1));steps++;
                    }
                }
            }
            for(auto& l:ls)l.masks.clear();
        }
    }
};
void negative(){
 G g(16);int a[]={-1,0,0,0,1,1,2,2,3,4,4,5,8,8,11,11};
 for(int i=1;i<16;i++){g[i].push_back(a[i]);g[a[i]].push_back(i);}
 Solver s;s.init(g,39);s.mult=1;s.offset=0;
 vector<int> ids;
 for(int i=0;i<32768;i++){
   s.add();if(s.ls.back().col==A{5,5,5})ids.push_back(i);
 }
 printf("%zu fits\n",ids.size());fflush(stdout);
 int mask=0;for(int i=1;i<16;i++)if(g[i].size()==1)mask|=1<<(i-1);
 printf("mask %d\n",mask);int fail=0,cnt=0,one=0;
 for(int x:ids)if(!(x&mask)){
 ++cnt;
 for(int j:ids){ if(s.good(x,j)){one++;if(s.good(j,x)){if(!fail)printf("pair %d %d\n",x,j);fail++;}} }
 s.tests.clear();s.losses.clear();
 }
 printf("anchors %d one %d pairs %d\n",cnt,one,fail);
    assert(ids.size()==16384 && cnt==64 && one==3840 && !fail);
}
struct General {
    int p[34]={},edge[34]={},mate[9][18]={};
    unsigned short forbid[1<<17]={};
    U allowed[512]={};
    mt19937 rng{58931};
    int pc(int a){return __builtin_popcount(a);}
    bool test(int t){
        int colors=3*t;
        fill(begin(forbid),end(forbid),0);
        for(int c=0;c<colors;c++){
            int rt[34]={},x[34]={};
            for(int i=1;i<34;i++)rt[i]=edge[i]>>c&1?i:rt[p[i]];
            for(int i=16;i<34;i++)x[rt[i]]|=1<<(i-16);
            for(int i=0;i<18;i++){
                int a=x[rt[16+i]]^(1<<i);
                assert(pc(a)<=1);
                mate[c][i]=a;
            }
            int old=0,cross=0;
            for(int i=1;i<(1<<17);i++){
                int s=i^(i>>1),a=__builtin_ctz(i),b=mate[c][a];
                if(b)cross+=bool(old&b)==bool(old&(1<<a))?1:-1;
                if(cross>=2)forbid[s]|=1<<c;
                old=s;
            }
        }
        vector<int> sets;
        vector<U> live,alt;
        int desc[34]={};
        for(int i=16;i<34;i++)desc[i]=1<<(i-16);
        for(int i=33;i;i--)desc[p[i]]|=desc[i];
        for(int i=1;i<16;i++)if(desc[i]>>17)desc[i]^=(1<<18)-1;
        vector<int> id(1<<17,-1);
        for(int s=1;s<(1<<17);s++){
            U ok=allowed[forbid[s]];
            if(!ok)continue;
            U yes=0,no=0;
            if(!(s&(s-1)))yes=ok;
            else{
                for(int j=0;j<int(sets.size()) && sets[j]<=s/2;j++){
                    int a=sets[j],b=s^a;
                    if((a&s)!=a||id[b]<0)continue;
                    U hit=live[j]&live[id[b]]&ok;
                    yes|=hit;no|=hit&(alt[j]|alt[id[b]]);
                }
                if(s!=(1<<17)-1&&find(desc+1,desc+16,s)==desc+16)no=yes;
            }
            if(yes){
                id[s]=sets.size();sets.push_back(s);
                live.push_back(yes);alt.push_back(no);
            }
        }
        assert(sets.back()==(1<<17)-1 && live.back()==allowed[0]);
        return alt.back()==0;
    }
    int run(const G& g,int t){
        int q=16,colors=3*t;
        for(int i=0;i<16;i++){
            for(int j:g[i])if(j>i)p[j]=i;
            for(int a=g[i].size();a<3;a++)p[q++]=i;
        }
        assert(q==34);
        int bit=0;
        for(int z=0;z<(1<<colors);z++)if(pc(z)==t-1){
            for(int s=0;s<(1<<colors);s++)if(!(s&~z))allowed[s]|=1ull<<bit;
            bit++;
        }
        assert(bit==(t==2?6:36));
        for(int attempt=1;attempt<=200;attempt++){
            for(;;){
                int load[9]={},rem[16];
                fill(rem,rem+16,(1<<colors)-1);
                for(int i=1;i<=33;i++){
                    int &r=rem[p[i]];
                    int z=0;
                    for(int j=0;j<t;j++){
                        int u=r,b=rng()%pc(u);
                        while(b--)u&=u-1;
                        z|=u&-u;r^=u&-u;
                    }
                    edge[i]=z;
                    if(i<16)rem[i]^=z;
                    for(int c=0;c<colors;c++)load[c]+=z>>c&1;
                }
                if(count(load,load+colors,11)==colors)break;
            }
            for(int i=0;i<16;i++){
                int a=edge[i];
                for(int j=1;j<=33;j++)if(p[j]==i)a|=edge[j];
                assert(a==(1<<colors)-1);
            }
            if(test(t))return attempt;
        }
        abort();
    }
};

int main(int argc,char** argv){
    if(argc==1){negative();return 0;}
    assert(argc==5);
    int start=atoi(argv[1]),stop=atoi(argv[2]),full=atoi(argv[3]),bound=atoi(argv[4]);
    vector<G> list{G(1)};
    for(int k=1;k<=stop;k++){
        if(k>=start){
            long long cnt=0,steps=0,peak=0;
            #pragma omp parallel for schedule(dynamic) reduction(+:cnt,steps) reduction(max:peak)
            for(int j=0;j<int(list.size());j++){
                if(k==16){
                    for(int t:{2,3}){
                        General a;int u=a.run(list[j],t);
                        cnt++;steps+=u;peak=max(peak,(long long)u);
                    }
                    continue;
                }
                Solver s;s.init(list[j],k<=full?4*k+5:bound);s.run();
                cnt+=s.cases;steps+=s.steps;peak=max(peak,(long long)s.ls.size());
            }
            printf("%d %zu %lld %lld %lld\n",k,list.size(),cnt,steps,peak);fflush(stdout);
        }
        if(k==stop)break;
        set<string> seen;vector<G> next;
        for(auto& g:list)for(int j=0;j<k;j++)if(g[j].size()<3){
            auto h=g;h[j].push_back(k);h.push_back({j});
            if(seen.insert(canon(h)).second)next.push_back(move(h));
        }
        list=move(next);
    }
}
```

```python
par=[-1,0,0,0,1,1,2,2,3,4,4,5,8,8,11,11]
for i in range(16):
    par.extend([i]*((2 if i else 3)-par.count(i)))
assert len(par)==34
U=1<<17
ones=(1<<U)-1
occ=[(ones//((1<<(1<<i))+1))<<(1<<i) for i in range(17)]+[0]
def verify(row):
    assert len(row)==33
    row=[0]+row
    for i in range(16):
        masks=[row[j] for j in range(1,34) if i in (j,par[j])]
        assert len(masks)==3 and all(m.bit_count()==2 for m in masks)
        assert masks[0]|masks[1]|masks[2]==63
    forbid=[]
    for c in range(6):
        rt=[0]
        for j in range(1,34):
            rt.append(j if row[j]>>c&1 else rt[par[j]])
        assert len(set(rt))==12
        once=twice=0
        for x in set(rt[16:]):
            z=[j for j in range(18) if rt[j+16]==x]
            if len(z)==1:continue
            a,b=z
            cut=occ[a]^occ[b]
            twice|=once&cut;once|=cut
        forbid.append(twice)
    for i in range(6):
        good=ones^1
        for j,f in enumerate(forbid):
            if j!=i:good&=~f
        dp={}
        while good:
            t=good&-good;good-=t;mask=t.bit_length()-1
            if mask&(mask-1)==0:dp[mask]=1;continue
            count=0
            for a,p in dp.items():
                if a>mask//2:break
                if a&mask==a:count+=p*dp.get(mask^a,0)
            if count:dp[mask]=min(2,count)
        if dp[U-1]!=1:return False
    return True
row=[20,3,40,40,3,36,24,5,6,17,24,34,24,34,5,18,36,10,17,5,34,48,9,36,10,20,9,3,36,20,9,34,24]
assert verify(row)
print('six deletions passed')
```
