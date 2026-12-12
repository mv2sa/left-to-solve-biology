"""Three explicit tanglegrams and two complete-grid upper bounds."""
import json


# Row tree, column tree, within-column trees, within-row trees.
GRIDS = {
    27: (
        ((0, 1), 2),
        (((0, 1), (2, 3)), ((4, 5), (6, (7, 8)))),
        [(1, (0, 2)), (0, (1, 2))] * 4 + [(1, (0, 2))],
        [(((0, 4), (2, 7)), (((1, 5), 6), (3, 8))),
         (((2, 6), (5, (0, 7))), ((3, 4), (1, 8))),
         (((3, 5), (0, 6)), ((4, (2, 7)), (1, 8)))],
    ),
    28: (
        ((0, 1), (2, 3)),
        (((0, 1), (2, 3)), ((4, 5), 6)),
        [((1, 2), (0, 3)), ((0, 2), (1, 3))] * 3 + [((1, 2), (0, 3))],
        [((3, (1, 5)), ((2, 4), (0, 6))),
         ((0, (2, 4)), ((1, 5), (3, 6))),
         (((3, 4), (1, 5)), (2, (0, 6))),
         ((0, (3, 5)), ((2, 4), (1, 6)))],
    ),
    30: (
        ((0, 1), ((2, 3), 4)),
        (((0, 1), 2), ((3, 4), 5)),
        [((1, 3), ((0, 2), 4)), ((0, 2), (3, (1, 4))),
         ((0, 3), (2, (1, 4))), ((1, 2), (3, (0, 4))),
         ((1, 3), ((0, 2), 4)), ((0, 2), (3, (1, 4)))],
        [((1, 4), ((2, 3), (0, 5))), ((0, 4), ((1, 3), (2, 5))),
         ((1, 3), ((2, 4), (0, 5))), ((0, 3), ((2, 4), (1, 5))),
         ((1, 4), ((2, 3), (0, 5)))],
    ),
}


def orders(tree):
    if isinstance(tree, int):
        yield (tree,)
    else:
        for a in orders(tree[0]):
            for b in orders(tree[1]):
                yield a + b
                yield b + a


def cost(seq, ref):
    pos = {x: i for i, x in enumerate(ref)}
    return sum(pos[x] > pos[y] for i, x in enumerate(seq) for y in seq[i+1:])


def optimize(top, attachments):
    layouts = [list(orders(t)) for t in attachments]
    def evaluate(order):
        picks = [min((cost(p, order), p) for p in options) for options in layouts]
        return sum(v for v, _ in picks), order, [p for _, p in picks]
    return min(map(evaluate, orders(top)))


def newick(t, leaf):
    if isinstance(t, int):
        return str(leaf(t))
    return "(" + newick(t[0], leaf) + "," + newick(t[1], leaf) + ")"


def choose2(k):
    return k * (k - 1) // 2


def witness(n):
    rt, ct, columns, rows = GRIDS[n]
    r, c = len(rows), len(columns)
    x, ro, inner_cols = optimize(rt, columns)
    y, co, inner_rows = optimize(ct, rows)
    left = [i*c+j for i in ro for j in inner_rows[i]]
    right = [i*c+j for j in co for i in inner_cols[j]]
    labels = list(range(n))
    assert sorted(left) == sorted(right) == labels and r*c == n
    value = choose2(r)*choose2(c) + x + y
    assert cost(left, right) == value
    print(json.dumps({
        "n": n, "crt": value, "local_minima": [x, y],
        "left_newick": newick(rt, lambda i: newick(rows[i], lambda j: i*c+j)) + ";",
        "right_newick": newick(ct, lambda j: newick(columns[j], lambda i: i*c+j)) + ";",
        "matching_by_label": labels,
    }))
    return value


def shapes(n, start=0):
    if n == 1:
        yield start
    for k in range(1, n//2 + 1):
        for i, a in enumerate(shapes(k, start)):
            for j, b in enumerate(shapes(n-k, start+k)):
                if 2*k != n or i <= j:
                    yield (a, b)


def profiles(top, n):
    # For each subset keep every distinct vector of optimal costs over
    # the reference orders. Each coordinate optimizes its own child flips.
    refs = [p for p in orders(top) if p[0] < p[-1]]
    assert len(refs) == 1 << (n-2)
    positions = [[p.index(i) for i in range(n)] for p in refs]
    table = {}
    for mask in range(1, 1 << n):
        if mask.bit_count() == 1:
            table[mask] = {(0,) * len(refs)}
            continue
        result = set()
        a = (mask - 1) & mask
        while a:
            b = mask ^ a
            if a < b:
                pairs = [(i, j) for i in range(n) if a >> i & 1
                         for j in range(n) if b >> j & 1]
                counts = [sum(p[i] > p[j] for i, j in pairs) for p in positions]
                split = [min(v, len(pairs)-v) for v in counts]
                for x in table[a]:
                    for y in table[b]:
                        result.add(tuple(i+j+k for i, j, k in zip(x, y, split)))
            a = (a - 1) & mask
        table[mask] = result
    return table[(1 << n) - 1]


def four_reach(vectors, target):
    # Nonincreasing profile sums. Allow repeated trees at every step.
    candidates = sorted(((sum(v), v) for v in vectors), reverse=True)
    width = len(candidates[0][1])
    def visit(first, copies, need):
        total = sum(need)
        for i in range(first, len(candidates)):
            weight, v = candidates[i]
            if copies * weight < total:
                break
            if copies == 1:
                if all(x >= y for x, y in zip(v, need)):
                    return True
            elif visit(i, copies-1, [a-b for a, b in zip(need, v)]):
                return True
        return False
    return visit(0, 4, [target]*width)


def certify(n, copies, limit):
    trees = list(shapes(n))
    assert len(trees) == {4: 2, 5: 3, 6: 6, 7: 11}[n]
    totals = []
    for tree in trees:
        vectors = profiles(tree, n)
        best = max(map(sum, vectors))
        totals.append(best)
        bound = best * copies // (1 << (n-2))
        if bound > limit:
            assert copies == 4 and not four_reach(vectors, limit+1)
    print("side", n, "best total", max(totals), "orders", 1 << (n-2), "bound", limit)


if not __debug__:
    raise RuntimeError("Certificate requires assertions")
values = {n: witness(n) for n in GRIDS}
certify(4, 7, 10)
certify(7, 4, 26)
certify(5, 6, 16)
certify(6, 5, 23)
assert values[28] == choose2(4)*choose2(7) + 10 + 26
assert values[30] == choose2(5)*choose2(6) + 16 + 23
assert values[27] == 148
print(json.dumps({"interval": [str(values[30])]*2}))
