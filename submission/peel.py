"""Symbolic GF(2)[t] recovery on Cartesian products, including heavy slices."""

from functools import reduce
from operator import xor
from itertools import product, combinations
from collections import Counter


def add(terms):
    return reduce(xor, terms, 0)


def peel(A, S):
    remaining = set(S)
    out = []
    while remaining:
        pivots = {}
        for j, N in enumerate(A):
            hit = N & remaining
            if j not in remaining and len(hit) == 1:
                pivots[min(hit)] = j
        if not pivots:
            return None
        out.append(pivots)
        remaining -= pivots.keys()
    return out


def path(n):
    return [set((i - 1, i + 1)) & set(range(n)) for i in range(n)]


def solve(A, B, S, h, trim=0):
    # n formal input variables, bit j+n*d holds the j-th coefficient at t^d
    a, b = len(A), len(B)
    grid = list(product(range(a), range(b)))
    n = len(grid)

    def apply(X):
        return {
            (i, j): (X[i, j] << n)
            ^ add(X[k, j] for k in A[i])
            ^ add(X[i, k] for k in B[j])
            for i, j in grid
        }

    def recover(F, G, Y, layers):
        X = {}
        for layer in layers:
            prev = X.copy()
            for i, p in layer.items():
                for j in range(len(G)):
                    X[i, j] = (
                        Y[p, j]
                        ^ (prev.get((p, j), 0) << n)
                        ^ add(prev.get((k, j), 0) for k in F[p])
                        ^ add(prev.get((p, k), 0) for k in G[j])
                    )
        return X

    good = {}
    for j in range(b):
        ball = {j}
        for _ in range(h - trim):
            ball = ball.union(*(B[k] for k in ball))
        local = {i for i, k in S if k in ball}
        plan = peel(A, local)
        if plan is not None and len(plan) <= h:
            good[j] = plan
    bad = peel(B, set(range(b)) - good.keys())
    if bad is None:
        return None

    def action(Y):
        X = {p: 0 for p in grid}
        for j, plan in good.items():
            G = recover(A, B, Y, plan)
            for i in range(a):
                X[i, j] = G.get((i, j), 0)
        partial = apply(X)
        residual = {(j, i): Y[i, j] ^ partial[i, j] for i, j in grid}
        Z = recover(B, A, residual, bad)
        for (j, i), u in Z.items():
            X[i, j] = u
        return X

    eye = {p: 1 << i for i, p in enumerate(grid)}
    support = {p: (u if p in S else 0) for p, u in eye.items()}
    assert max(action(eye).values()).bit_length() <= n * (h + len(bad))
    return action(apply(support)) == support, len(bad)


if __name__ == "__main__":
    hist = Counter()
    A = path(4)
    B = path(5)
    pts = list(product(range(4), range(5)))
    for h in [1, 2]:
        for k in range(1, 5):
            for s in combinations(pts, k):
                val = solve(A, B, s, h)
                if val is not None:
                    ok, depth = val
                    assert ok
                    hist[h, depth] += 1
    print(sum(hist.values()), "local hypotheses met; full polynomial identities pass")
    print("counts by (inner depth budget,outer rounds)", sorted(hist.items()))
    p = path(2)
    diag = {(0, 0), (1, 1)}
    assert solve(p, p, diag, 1) is None
    assert solve(p, p, diag, 1, trim=1) == (False, 0)
    print("shortening the good-center radius by one fails on a square diagonal")
