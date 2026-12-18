"""Exact local and spectral checks on a one-cell-high strip."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product


# Zero exterior, two rotated rows. A solid plaquette covers both rows.
# Hence they agree, and in the common row every run of ones has length >=2.
def lists(n):
    ans = defaultdict(list)
    for x in product(range(4), repeat=n + 2):
        row = "".join(format(a, "02b") for a in x)
        if "010" not in "0" + row + "0":
            ans[x[0], x[-1]].append(x[1:-1])
    return ans


def blocks(xs, i):
    classes = defaultdict(list)
    for j, x in enumerate(xs):
        classes[x[:i] + x[i + 1 :]].append(j)
    return list(classes.values())


def apply(x, groups):
    y = x.copy()
    for b in groups:
        avg = sum((x[j] for j in b), F(0)) / len(b)
        for j in b:
            y[j] = avg
    return y


def endpoint(xs, i, j):
    p = [blocks(xs, v) for v in range(4)]
    for val in range(4):
        x = [int(w[i] == val) for w in xs]
        y = x
        for c in [0, 2, 1, 3, 3, 1, 2, 0]:
            y = apply(y, p[c])
        for a in range(4):
            if sum(y[t] - x[t] for t, w in enumerate(xs) if w[j] == a) != 0:
                return False
    return True


boundary = lists(4)
bad = 0
for xs in boundary.values():
    assert endpoint(xs, 0, 3) and endpoint(xs, 3, 0)
    bad += not endpoint(xs, 0, 2)
assert bad > 0
print("distance-three tests:", 2 * len(boundary), "distance-two failures:", bad)
pairs = 0
for a, b in combinations(boundary, 2):
    if a[1] != b[1]:
        continue

    def pin(z):
        xs = boundary[z]
        ys = [w for w in xs if w[0] == 3]
        assert 16 * len(ys) >= len(xs)
        return ys

    assert pin(a) == pin(b)
    pairs += 1
print("one-cell changes with matching pinned lists:", pairs)


# Exact gap test by completing squares on H-tI+tJ/N+J/N.
# The constant vector has eigenvalue one. Others have eigenvalue gap_i-t.
def above(xs, t):
    n = len(xs)
    a = [[(1 + t) / n + (3 - t) * (i == j) for j in range(n)] for i in range(n)]
    for k in range(3):
        for b in blocks(xs, k):
            for i, j in product(b, repeat=2):
                a[i][j] -= F(1, len(b))
    for k in range(n):
        if a[k][k] <= 0:
            return False
        for i in range(k + 1, n):
            s = a[k][i] / a[k][k]
            for j in range(i, n):
                a[i][j] -= s * a[k][j]
    return True


small = lists(3)
lo, hi = F(404661, 1000000), F(404662, 1000000)
assert all(above(xs, lo) for xs in small.values())
failed = [k for k, xs in small.items() if not above(xs, hi)]
assert failed == [(3, 3)]
print(
    "minimum restricted 3x1 strip gap in (0.404661,0.404662]; upper test fails at",
    failed,
)
