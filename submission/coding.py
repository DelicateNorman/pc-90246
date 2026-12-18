"""Independent enumeration on a rotated 4x4 torus, using integer masks."""

from itertools import product
from collections import defaultdict


def bit(i, j):
    return 1 << ((i % 4) + 4 * (j % 4))


squares = [
    sum(bit(i + x, j + y) for x, y in product(range(2), repeat=2))
    for j in range(4)
    for i in range(4)
]
cells = [squares[i] for i in (0, 2, 8, 10)]
full = (1 << 16) - 1
unions = {0}
for p in squares:
    unions |= {a | p for a in unions}


# A different construction: enumerate maximal independent sets in the
# 32-vertex physical incidence graph by maximal cliques in its complement.
def maximal(r, p, x):
    if not p | x:
        yield r
        return
    u = ((p | x) & -(p | x)).bit_length() - 1
    todo = p & ~adj[u]
    while todo:
        b = todo & -todo
        nbr = adj[b.bit_length() - 1]
        yield from maximal(r | b, p & nbr, x & nbr)
        p ^= b
        x |= b
        todo ^= b


adj = []
for i in range(32):
    neighbors = (
        squares[i - 16]
        if i >= 16
        else sum(1 << (16 + j) for j, p in enumerate(squares) if p & (1 << i))
    )
    adj.append(((1 << 32) - 1) ^ neighbors ^ (1 << i))
states = list(maximal(0, (1 << 32) - 1, 0))
assert {full ^ (r & full) for r in states} == unions
assert len(unions) == len(states)
for r in states:
    x = full ^ (r & full)
    assert r >> 16 == sum(1 << j for j, p in enumerate(squares) if p & x == p)
    assert all(x | c in unions for c in cells)
print("physical maximal sets = rotated unions:", len(states))

# Partition by the *physical* exterior (free precisely the incident odds)
# and by the retained bits. Compare full uniform lists in every fiber.
groups = 0
wrong = 0
pins = 0
for keep in product(range(2), repeat=4):
    interior = sum(c * b for b, c in zip(keep, cells))
    odd = sum(1 << (16 + j) for j, p in enumerate(squares) if p & interior)
    by_old = defaultdict(list)
    by_new = defaultdict(list)
    for r in states:
        x = full ^ (r & full)
        by_old[r & ~(interior | odd)].append(x & interior)
        by_new[x & ~interior].append(x & interior)
    assert len(by_new) == len(by_old)
    for r, choices in by_old.items():
        outside = (full ^ r) & (full ^ interior)
        assert by_new[outside] == choices
        groups += 1
        if interior == cells[0]:
            # Deliberately freeze all odd sites too; the physical list becomes a singleton.
            wrong += len(choices) > 1
    if sum(keep) != 2:
        continue
    for exterior_cell in cells:
        if exterior_cell & interior:
            continue
        for outside, choices in by_new.items():
            new = outside | exterior_cell
            if new == outside:
                continue
            assert new in by_new
            # All interior cells in this tiny torus are neighbors.
            assert interior in choices and interior in by_new[new]
            pins += 1
assert wrong > 0
print("matched exterior fibers:", groups, "solid pins:", pins)
print("wrong all-odd freezing rejected in", wrong, "fibers")
