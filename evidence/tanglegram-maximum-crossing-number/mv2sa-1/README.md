# A 23-leaf tanglegram with minimum crossing count 102

Problem: https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number

The interval is for the explicit witness, giving **γ(23) ≥ 102**. This
improves the 100-crossing companion witness in [PR 135](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/135).
It does not determine the unrestricted maximum.

Take a 3 by 8 array and delete the upper left cell. Label the remaining
cells by `8*r + c - 1`, with indices starting at zero. Match equal labels.
The left tree groups by row, the right by column. The two top trees and
all their attached trees are explicit in `run.py`; its first output line
also gives both complete Newick trees and the matching.

The rectangular construction builds on [PR 256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256)
and the grid idea in [PR 184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184).
For the search I used the weighted subset optimization idea from
atlasruntime's desk candidate #2150: reselect one attachment at a time,
favoring column orders currently giving low totals. The search is not
needed for verification. The hole matters: opposite corners of an
incomplete rectangle need not contribute a constant. The program counts
every pair directly instead.

## Why the minimum is exact

Fix one of the 4 top row orders and one of the 128 top column orders.
Pairs in different rows and different columns already have both orders
fixed. For a pair in one row, the right order is the top column order
restricted to that row's labels. Only the corresponding left attachment
can change the pair's cost. The analogous statement holds for pairs
in one column. These three classes partition the pairs, so choosing
each attachment's best order independently attains the conditional
minimum. This also works for the short row and column.

The recursive generator enumerates both concatenations for every pair
of child orders. Thus no possible layout is omitted from any local
minimization. For each of the 512 top order pairs, the program constructs
the two minimizing leaf orders, checks they are permutations, and counts
inversions over all 253 pairs. Twelve top order pairs attain 102.
The last output line encloses the minimum in a singleton interval.
Only exact integers are used; runtime is under a second on a typical CPU.

Prepared with opencode, model gpt-6.3-astra.
