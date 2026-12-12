"""Exact layout minimum on a 3 by 8 grid with cell (0,0) removed."""
import json


ROWS = ((0, 1), 2)
COLS = (((0, 1), (2, 3)), ((4, 5), (6, 7)))
IN_ROW = (
    (((3, 5), (1, 6)), ((2, 4), 7)),
    (((1, 5), (2, 6)), ((0, 4), (3, 7))),
    (((3, 4), (1, 6)), ((2, 5), (0, 7))),
)
IN_COL = ((1, 2),) + (((0, 2), 1),) * 7


def orders(tree):
    if isinstance(tree, int):
        yield (tree,)
        return
    for a in orders(tree[0]):
        for b in orders(tree[1]):
            yield a + b
            yield b + a


def best_order(tree, reference):
    rank = {v: i for i, v in enumerate(reference)}

    def inversions(order):
        return sum(rank[a] > rank[b] for i, a in enumerate(order) for b in order[i+1:])

    return min(orders(tree), key=inversions)


def cell(row, col):
    return 8 * row + col - 1


def newick(tree, leaf):
    if isinstance(tree, int):
        return str(leaf(tree))
    return "(" + newick(tree[0], leaf) + "," + newick(tree[1], leaf) + ")"


def minimum():
    # A row's internal order matters only against the top column order,
    # and conversely. Optimize all attachments before joining the sides.
    left_orders = {}
    for cols in orders(COLS):
        left_orders[cols] = [best_order(tree, cols) for tree in IN_ROW]
    right_orders = {}
    for rows in orders(ROWS):
        right_orders[rows] = [best_order(tree, rows) for tree in IN_COL]

    labels = list(range(23))
    counts = []
    for rows, within_cols in right_orders.items():
        for cols, within_rows in left_orders.items():
            left = [cell(r, c) for r in rows for c in within_rows[r]]
            right = [cell(r, c) for c in cols for r in within_cols[c]]
            if sorted(left) != labels or sorted(right) != labels:
                raise ValueError("Invalid matching")
            pos = {v: i for i, v in enumerate(right)}
            counts.append(sum(pos[a] > pos[b] for i, a in enumerate(left) for b in left[i+1:]))
    if len(counts) != 512:
        raise ValueError("Incomplete top layout enumeration")
    print(json.dumps({
        "left_newick": newick(ROWS, lambda r: newick(IN_ROW[r], lambda c: cell(r, c))) + ";",
        "right_newick": newick(COLS, lambda c: newick(IN_COL[c], lambda r: cell(r, c))) + ";",
        "matching_by_label": labels,
        "optimal_top_layout_pairs": counts.count(min(counts)),
    }))
    return min(counts)


value = str(minimum())
print(json.dumps({"interval": [value, value]}))
