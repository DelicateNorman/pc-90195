"""Exact detection checks with packed GF(2) rows, independent of Jordan theory."""

from itertools import product, combinations_with_replacement


def echelon(rows):
    basis = {}
    for r in rows:
        while r:
            j = r.bit_length() - 1
            if j not in basis:
                basis[j] = r
                break
            r ^= basis[j]
    return basis


def kernel(rows, n):
    b = echelon(rows)
    for j in range(n):
        if j in b:
            continue
        v = 1 << j
        for a in sorted(b):
            if (b[a] & v).bit_count() % 2:
                v |= 1 << a
        yield v


def graph(m, n, x):
    links = [set() for _ in range(m + n)]
    for i, j in product(range(m), range(n)):
        if (x >> (i * n + j)) & 1:
            links[n + i].add(j)
            links[j].add(n + i)
    return n, links


def arrays(graphs):
    pts = list(product(*(range(len(g)) for n, g in graphs)))

    def odd(p):
        return sum(i >= n for i, (n, _) in zip(p, graphs)) % 2

    physical = {p: i for i, p in enumerate(q for q in pts if not odd(q))}
    N = len(physical)
    checks = [q for q in pts if odd(q)]

    def support(v, i):
        return sum(1 << physical[v[:i] + (w,) + v[i + 1 :]] for w in graphs[i][1][v[i]])

    xyz = [[support(p, i) for p in checks] for i in range(3)]
    # Lower bits X, upper Z; the Y action contributes to both.
    gen = [(x ^ y) | ((z ^ y) << N) for x, y, z in zip(*xyz)]
    synd = [(z ^ y) | ((x ^ y) << N) for x, y, z in zip(*xyz)]
    assert all((a & b).bit_count() % 2 == 0 for a in gen for b in synd)
    tests = []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        vecs = kernel([a ^ b for a, b in zip(xyz[j], xyz[k])], N)
        tests.append(
            [v << N if i == 0 else (v | (v << N)) if i == 1 else v for v in vecs]
        )
    return N, gen, synd, tests


def check(graphs):
    N, gen, synd, tests = arrays(graphs)
    rank = len(echelon(gen))
    rows = synd + sum(tests, [])
    assert all((a & b).bit_count() % 2 == 0 for a in gen for b in rows)
    assert len(echelon(rows)) + rank == 2 * N
    return N, N - rank


if __name__ == "__main__":
    allgraphs = [
        graph(m, n, x)
        for m, n in product((1, 2), repeat=2)
        for x in range(1 << (m * n))
    ]
    vals = [check(g) for g in combinations_with_replacement(allgraphs, 3)]
    print(
        "all 1,2 by 1,2 triples up to axis permutation:",
        len(vals),
        "K>0:",
        sum(k > 0 for _, k in vals),
    )
    for i in range(3):
        G = [graph(1, 1, 0)] * 3
        G[i] = graph(1, 2, 3)
        N, gen, synd, tests = arrays(G)
        partial = synd + tests[(i + 1) % 3] + tests[(i + 2) % 3]
        assert len(echelon(partial)) + len(echelon(gen)) < 2 * N
        print("omission", i + 1, "misses a logical class")
