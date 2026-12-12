# Three tanglegrams and two sharp rectangular bounds

For [the maximum crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number),
the three explicit witnesses give **γ(27) ≥ 148, γ(28) ≥ 162 and γ(30) ≥ 189**.
The machine-compared interval is the exact crossing number of the 30-leaf
witness. All three minima are checked. In addition, 162 and 189 are the
respective **maxima over complete 4 by 7 and 5 by 6 grids** as defined
below. These upper bounds do not apply to unrestricted tanglegrams.

## Definition and exact minima

For an r by c grid use one leaf per cell, with label `i*c+j` on both
sides, matching equal labels. On the left, an arbitrary rooted binary
tree orders the rows, with an arbitrary binary tree of column labels
attached at each row. On the right interchange rows and columns. No
balance, symmetry or common shape is required. `GRIDS` specifies the
trees. The replay prints both full Newick trees and the matching.

Each choice of two rows and two columns gives two diagonal pairs, exactly
one of which crosses, whatever the layout. For pairs sharing a column,
only the left row order and that column's right attachment matter. For
each top order one can thus minimize each attachment separately. The
same holds for pairs sharing a row, using disjoint flips. The program
enumerates both child orders recursively at every vertex for each of
these problems and adds the minima. It then reconstructs full minimizing
orders and recounts their inversions as a check.

| Grid | Diagonal | Same column | Same row | Minimum |
|---|---:|---:|---:|---:|
| 3 by 9 | 108 | 4 | 36 | 148 |
| 4 by 7 | 126 | 10 | 26 | 162 |
| 5 by 6 | 150 | 16 | 23 | 189 |

## Why larger values are impossible in the two stated classes

Fix a top tree on m labels. Relabelling it just permutes the available
attachment trees. Generate all unordered top shapes by the two child
sizes, keeping only nondecreasing shape indices for equal sizes. This
gives 2, 3, 6 and 11 shapes for m = 4, 5, 6 and 7. The enumeration order
is independent of the starting label. An order and its reversal have
the same minimum against any attachment because the latter can also be
reversed. Use the member whose first label is smaller than its last.

The **profile** of an attachment lists its minimum inversion count for
every retained top order. On each nonempty subset keep all distinct
profiles achievable by one tree. Singletons give zero. For an unordered
split A,B, add the two child profiles and, in each coordinate, the
smaller of the two possible cross-child inversion counts. Each pair is
decided at its lowest common ancestor, so this recurrence is exact.
Merging equal vectors is safe: no use of an attachment depends on any
other property of its tree.

For k attachments the objective is the minimum coordinate of their
profile sum. This cannot exceed its average. The best individual
profile totals, maximized also over top shapes, are respectively 6/4,
22/8, 76/16 and 220/32 expressed as total/orders. Taking the floor
**after** multiplying by the number of attachments bounds the 5 by 6
sides by 16 and 23 and the four-label side of the 4 by 7 grid by 10.

On seven labels the average only gives 27. To rule out 27, `four_reach`
tries multisets of four profiles of the *same* top shape, including
repetitions, in nonincreasing total order. The residual vector is the
constant 27 minus the profiles already chosen. If the next total times
the remaining number of slots is smaller than the residual sum, even
repeating that total cannot suffice. At the final slot the comparison
is coordinatewise. No multiset reaches 27. Thus the bound is 26,
attained by the displayed witness.

## Provenance and reproducibility

This builds on the rectangle idea in [PR 184](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/184)
and [PR 256](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/256)
and the averaging argument in atlasruntime's desk candidate #2150.
The new seven-label step retains whole vectors because their averages
alone do not settle the bound. I found the attachments by repeatedly
optimizing a single tree with extra weight on currently low coordinates.
The search is unnecessary for verification. A separate check from the
printed trees via signed child-intersection determinants gave maximum
agreements minus disagreements of 55, 54 and 57 respectively.

Run `python3 -I run.py` with assertions enabled. The certificate uses
only exact integers and the standard library. No external data are
needed. Prepared with opencode, model gpt-6.3-astra.
