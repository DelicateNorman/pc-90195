"""Check the central vanishing conclusion by elimination, not polynomial substitution."""

from itertools import product, combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from detect import echelon, kernel
from peel import path, peel


def vanishes(A, B, S, T, R):
    # Ungraded, center graph a path with root 0, arbitrary outer boundary data.
    # Beyond the ball no constraints. Variables are the two free components.
    a, b = len(A), len(B)
    pairs = list(product(range(a), range(b)))

    def row(bits):
        mask = 0
        for h in bits:
            mask ^= 1 << h
        return mask

    test = list(
        kernel(
            [
                row([u * b + j for u in A[i]] + [i * b + v for v in B[j]])
                for i, j in pairs
            ],
            a * b,
        )
    )
    if not test:
        return None
    V = {}
    for layer, i, j in product(range(R + 1), range(a), range(b)):
        if layer == R or (i in S and j in T):
            for kind in range(2):
                V[kind, layer, i, j] = 1 << len(V)

    def x(layer, i, j):
        return V.get((0, layer, i, j), 0)

    def y(layer, i, j):
        return V.get((1, layer, i, j), 0)

    eq = []
    for layer in range(R):
        for i, j in pairs:
            m = x(layer - 1, i, j) ^ x(layer + 1, i, j)
            for v in B[j]:
                m ^= x(layer, i, v) ^ y(layer, i, v)
            for u in A[i]:
                m ^= y(layer, u, j)
            eq.append(m)
    rank = len(echelon(eq))
    for f in test:
        m = 0
        for i, j in pairs:
            if (f >> (i * b + j)) & 1:
                m ^= x(0, i, j)
        eq.append(m)
    return len(echelon(eq)) == rank


if __name__ == "__main__":
    tested = 0
    bad = []
    for n in range(2, 6):
        A = path(n)
        sets = []
        for k in range(1, n):
            for s in combinations(range(n), k):
                v = peel(A, s)
                if v is not None:
                    sets.append((s, len(v)))
        for (S, a), (T, b) in product(sets, repeat=2):
            assert vanishes(A, A, S, T, a + b + 1)
            tested += 1
            if not vanishes(A, A, S, T, 1):
                bad.append((n, S, T))
    print("path pairs: full-radius checks passed", tested)
    assert bad
    print("radius one fails", len(bad), "first example", bad[0])
