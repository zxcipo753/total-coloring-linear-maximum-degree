#!/usr/bin/env python3
"""Finite examples for Total coloring graphs of linear maximum degree.

Run with ordinary Python and assertions enabled. The JSON records mathematical
outputs. Wall time and peak memory, where available, are reported to the terminal.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from random import Random
from tempfile import NamedTemporaryFile
import json
import os
import sys
import time

os.environ["OMP_NUM_THREADS"] = "1"


def edge(u, v):
    assert u != v
    return (u, v) if u < v else (v, u)


def adjacency(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        assert u != v and v not in adj[u]
        adj[u].add(v)
        adj[v].add(u)
    return adj


def palettes(n, colors):
    used = [set() for _ in range(n)]
    for (u, v), c in colors.items():
        assert c not in used[u] and c not in used[v]
        used[u].add(c)
        used[v].add(c)
    return used


def total_check(n, edges, labels, colors, q):
    assert set(colors) == set(edges) and len(labels) == n
    used = palettes(n, colors)
    assert all(0 <= c < q for c in colors.values())
    assert all(0 <= c < q and c not in used[v] for v, c in enumerate(labels))
    assert all(labels[u] != labels[v] for u, v in edges)


def matching(options):
    """Saturate every left vertex, returning its distinct right partner."""
    right = {}

    def augment(u, seen):
        for v in sorted(options[u]):
            if v in seen:
                continue
            seen.add(v)
            if v not in right or augment(right[v], seen):
                right[v] = u
                return True
        return False

    assert all(augment(u, set()) for u in range(len(options)))
    pairs = dict((u, v) for v, u in right.items())
    return [pairs[u] for u in range(len(options))]


BASE = (
    [(i, (i + 1) % 5) for i in range(5)]
    + [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    + [(i, 5 + i) for i in range(5)]
)
BASE_V = [0, 1, 2, 0, 1, 3, 0, 0, 2, 3]
BASE_E = [2, 0, 1, 2, 3, 2, 1, 1, 0, 2, 1, 3, 3, 3, 0]


def petersen_blowup(t):
    assert t % 2
    vertices = [BASE_V[b] * t + (2 * i) % t for b in range(10) for i in range(t)]
    colors = {}
    for b, c in enumerate(BASE_V):
        for i, j in combinations(range(t), 2):
            colors[edge(b * t + i, b * t + j)] = c * t + (i + j) % t
    for (a, b), c in zip(BASE, BASE_E):
        for i, j in product(range(t), repeat=2):
            colors[edge(a * t + i, b * t + j)] = c * t + (i + j) % t
    return vertices, colors


def glued_certificates():
    """Join three explicitly colored blocks by two degree-preserving edge switches."""
    sizes = []
    for t in (3, 5, 9):
        labels, colors = petersen_blowup(t)
        d, q = 4 * t - 1, 4 * t + 1
        pet = list(colors)
        a = len(labels)
        labels.extend(2 * i % q for i in range(d + 1))
        clique = []
        for i, j in combinations(range(d + 1), 2):
            e = edge(a + i, a + j)
            colors[e] = (i + j) % q
            clique.append(e)
        b = len(labels)
        labels.extend([d] * d + [d + 1] * d)
        bip = []
        for i, j in product(range(d), repeat=2):
            e = edge(b + i, b + d + j)
            colors[e] = (i + j) % d
            bip.append(e)
        base_adj = adjacency(10, [edge(*pair) for pair in BASE])
        expected = {
            (u, v)
            for u, v in combinations(range(a), 2)
            if u // t == v // t or v // t in base_adj[u // t]
        }
        expected.update(combinations(range(a, b), 2))
        expected.update(product(range(b, b + d), range(b + d, b + 2 * d)))
        assert expected == set(colors)
        touched = set()
        for block in (clique, bip):
            found = False
            for u, v in pet:
                if {u, v} & touched:
                    continue
                for orig in block:
                    if colors[u, v] != colors[orig]:
                        continue
                    for x, y in (orig, orig[::-1]):
                        if labels[u] == labels[x] or labels[v] == labels[y]:
                            continue
                        c = colors.pop((u, v))
                        assert colors.pop(orig) == c
                        colors[edge(u, x)] = colors[edge(v, y)] = c
                        expected.difference_update(((u, v), orig))
                        expected.update((edge(u, x), edge(v, y)))
                        touched.update((u, v))
                        found = True
                        break
                    if found:
                        break
                if found:
                    break
            assert found
        n = len(labels)
        adj = adjacency(n, colors)
        assert all(len(s) == d for s in adj)
        reach, stack = {0}, [0]
        while stack:
            for v in adj[stack.pop()] - reach:
                stack.append(v)
                reach.add(v)
        assert len(reach) == n
        assert sum(v in adj[u] for u, v in clique) == len(clique) - 1
        assert sum(v in adj[u] for u, v in bip) == d * d - 1
        total_check(n, expected, labels, colors, q)
        # Odd order, irregular degrees, disconnected and a degree-zero row.
        total_check(n + 1, expected, labels + [0], colors, q)
        smaller = {e: c for e, c in colors.items() if n - 1 not in e}
        total_check(n - 1, smaller, labels[:-1], smaller, q)
        sizes.append((n, d, q))
    return [dict(order=n, degree=d, colors=q) for n, d, q in sizes]


def switch_certificates():
    for length in range(2, 10):
        start = {edge(i, i + 1): (i % 2) for i in range(length)}
        # Off-path witnesses make unintended palette changes visible.
        n = 2 * (length + 1)
        for i in range(length + 1):
            start[edge(i, i + length + 1)] = 4 + i
        old = palettes(n, start)
        after = dict(start)
        for i in range(length):
            e = edge(i, i + 1)
            after[e] = 1 - after[e]
        new = palettes(n, after)
        assert new[1:length] == old[1:length] and new[length + 1 :] == old[length + 1 :]
        assert new[0] == (old[0] - {0}) | {1}
        last = (length - 1) % 2
        assert new[length] == (old[length] - {last}) | {1 - last}
        if length % 2:
            after[0, length] = 0
            expected = [s.copy() for s in old]
            expected[0].add(1)
            expected[length].add(1)
            assert palettes(n, after) == expected
    # Matching edges and row pairs for each request color deliberately disagree.
    match = [(0, 1), (2, 3), (4, 5)]
    demands = [(0, 2, 1), (1, 4, 2), (3, 5, 3)]
    original, switched, next_row = {}, {}, 6
    for u, v, c in demands:
        walk = [u, next_row, next_row + 1, next_row + 2, next_row + 3, v]
        next_row += 4
        for i, (x, y) in enumerate(zip(walk, walk[1:])):
            original[edge(x, y)] = c if i % 2 else 0
            switched[edge(x, y)] = 0 if i % 2 else c
    for e in match:
        switched[e] = 0
    old, new = palettes(next_row, original), palettes(next_row, switched)
    expected = [s.copy() for s in old]
    for u, v, c in demands:
        expected[u].add(c)
        expected[v].add(c)
    assert new == expected and set(switched) == set(original) | set(match)
    return {
        "path_lengths": list(range(2, 10)),
        "cross_paired_matching_edges": len(match),
    }


def walks(adj, length):
    result = []
    for source in range(len(adj)):
        row = [int(i == source) for i in range(len(adj))]
        for _ in range(length):
            row = [sum(row[u] for u in nbrs) for nbrs in adj]
        result.append(row)
    return result


def spectrum_and_walks():
    """Compute exact spectral, cut and walk bounds on two ordinary graph families."""
    # Complete four-partite graph with parts of size 2: spectrum 1, 0, -1/3.
    n, d = 8, 6
    es = [(u, v) for u, v in combinations(range(n), 2) if u // 2 != v // 2]
    adj = adjacency(n, es)
    # Verify eigenvalue identities on a spanning collection of eigenvectors.
    for i in range(4):
        x = [int(v == 2 * i) - int(v == 2 * i + 1) for v in range(n)]
        assert all(sum(x[u] for u in ns) == 0 for ns in adj)
    for i in range(1, 4):
        x = [int(v // 2 == i) - int(v // 2 == 0) for v in range(n)]
        assert all(sum(x[u] for u in ns) == -2 * x[v] for v, ns in enumerate(adj))
    alpha = F(1)
    delta = F(1)
    beta = F(1)
    for signs in product((-1, 0, 1), repeat=n):
        size = sum(s != 0 for s in signs)
        if size:
            bad = sum(
                2
                if signs[u] == signs[v] != 0
                else int((signs[u] == 0) != (signs[v] == 0))
                for u, v in es
            )
            beta = min(beta, F(bad, d * size))
        if size == n:
            internal = sum(signs[u] == signs[v] for u, v in es)
            delta = min(delta, F(internal, d * n))
            size_plus = signs.count(1)
            if 0 < size_plus <= n // 2:
                alpha = min(alpha, F(len(es) - internal, d * size_plus))
    assert beta >= min(alpha, alpha * delta / 2, delta) > 0
    assert 1 >= alpha**2 / 2 and F(2, 3) >= beta**2 / 2
    cliques = [
        s
        for k in range(1, n + 1)
        for s in combinations(range(n), k)
        if all(v in adj[u] for u, v in combinations(s, 2))
    ]
    assert max(map(len, cliques)) == 4
    assert all(len(s) <= (1 - alpha * min(1, F(n, d) - 1)) * d + 1 for s in cliques)
    assert all(x > 0 for row in walks(adj, 3) for x in row)
    # A(P[K_t]) = (A(P)+I) tensor J_t - I. Check the base polynomial.
    p = adjacency(10, [edge(*e) for e in BASE])
    assert all(
        sum(k in p[j] for k in p[i]) == (3 if i == j else int(j not in p[i]))
        for i in range(10)
        for j in range(10)
    )
    vals = []
    for t in (3, 5):
        labels, colors = petersen_blowup(t)
        n, d = len(labels), 4 * t - 1
        adj = adjacency(n, colors)
        assert all(len(s) == d for s in adj)
        w = walks(adj, 5)
        lo = min(min(row) for row in w)
        assert lo > 0 and all(w[i][j] == w[j][i] for i in range(n) for j in range(n))
        rho = F(max(2 * t - 1, t + 1), d)
        assert all(
            abs(F(w[i][j], d**5) - F(1, n)) <= rho**3 / d
            for i in range(n)
            for j in range(n)
        )
        vals.append((n, lo))
    return {
        "expansion": str(alpha),
        "signed_ratio": str(beta),
        "internal_edge_fraction": str(delta),
        "blowup_walk_minima": vals,
    }


def hall_and_spares():
    """Match independent groups to names, then certify every prescribed parity."""
    labels, graph = petersen_blowup(5)
    n = len(labels)
    d, q = 21, 23
    markers = {5, 17}
    names = sorted(set(range(q)) - markers)
    ext = [{v % q, (v + 6) % q} for v in range(n)]
    earlier = [{(3 * v + 1) % q} for v in range(n)]
    classes = defaultdict(list)
    base_three = (0, 1, 0, 1, 2, 1, 0, 2, 2, 1)
    assert all(base_three[u] != base_three[v] for u, v in BASE)
    # This seed has chromatic slack already on the unpadded graph.
    seed = [5 * base_three[v // 5] + v % 5 for v in range(n)]
    assert len(set(seed)) == 15 and all(seed[u] != seed[v] for u, v in graph)
    for v, c in enumerate(seed):
        classes[c].append(v)
    groups = [vs[i : i + 4] for vs in classes.values() for i in range(0, len(vs), 4)]
    while len(groups) < len(names):
        largest = max(groups, key=len)
        groups.append([largest.pop()])
    assert len(groups) == len(names) and all(groups)
    board = [
        sorted(set(names) - set.union(*(ext[v] | earlier[v] for v in g)))
        for g in groups
    ]
    assigned = matching(board)
    f = [-1] * n
    for g, c in zip(groups, assigned):
        for v in g:
            f[v] = c
    assert all(f[u] != f[v] for u, v in graph)
    assert all(c not in ext[v] | earlier[v] | markers for v, c in enumerate(f))
    odd = [
        c for c in range(q) if sum(c not in ext[v] and c != f[v] for v in range(n)) % 2
    ]
    assert len(odd) <= n and (n - len(odd)) % 2 == 0
    slots = odd.copy()
    for j in range((n - len(odd)) // 2):
        slots += [j % q] * 2
    mates = matching(
        [[v for v in range(n) if c not in ext[v] and c != f[v]] for c in slots]
    )
    spare = dict(zip(mates, slots))
    P = [set(range(q)) - ext[v] - {f[v], spare[v]} for v in range(n)]
    assert all(len(cols) == d - len(ext[v]) == 19 for v, cols in enumerate(P))
    assert all(sum(c in cols for cols in P) % 2 == 0 for c in range(q))
    assert max(Counter(slots).values()) <= 1 + 2 * ((n + 2 * q - 1) // (2 * q))
    return {
        "rows": n,
        "names": len(names),
        "odd_columns": len(odd),
        "maximum_spare_multiplicity": max(Counter(slots).values()),
    }


def shore_slots():
    """Check color multiplicities, rounding and both shore totals on finite boards."""
    rng = Random(30208)
    count, signs = 0, set()
    for q in (16, 17, 28, 29):
        d = q - 2
        for _ in range(150):
            D = [rng.randrange(-2, 3) for _ in range(q)]
            if sum(D) % 2 or abs(sum(D)) > 6:
                continue
            h = sum(D) // 2
            signs.add((q % 2, (h > 0) - (h < 0)))
            for scale in (1, 2):
                a, b = scale * d + max(h, 0), scale * d + max(-h, 0)
                P, N = sum(max(0, j) for j in D), sum(max(0, -j) for j in D)
                Z = 2 * a - P
                red_n = (q + int(h >= 0)) // 2
                ids = sorted(range(q), key=D.__getitem__, reverse=True)
                red, blue = ids[:red_n], ids[red_n:]
                assert sum(D[c] for c in red) >= h
                need_r = max(0, a - sum(max(D[c], 0) for c in red))
                need_b = max(0, b - sum(max(-D[c], 0) for c in blue))
                assert Z == 2 * b - N and need_r + need_b <= Z
                red_units = need_r + (Z - need_r - need_b) // 2
                z = [0] * q
                for group, units in ((red, red_units), (blue, Z - red_units)):
                    for j in range(units):
                        z[group[j % len(group)]] += 1
                ac = [max(0, j) + k for j, k in zip(D, z)]
                bc = [max(0, -j) + k for j, k in zip(D, z)]
                assert sum(ac) == 2 * a and sum(bc) == 2 * b
                assert sum(ac[c] for c in red) >= a and sum(bc[c] for c in blue) >= b
                assert [x - y for x, y in zip(ac, bc)] == D
                count += 1
    assert len(signs) == 6
    return {"boards": count, "parity_and_sign_combinations": len(signs)}


def obstructions():
    n = 64  # Three coordinates over F4, with packed 2-bit coefficients.

    def scale(v):
        return sum((0, 2, 3, 1)[(v >> k) & 3] << k for k in (0, 2, 4))

    C = {edge(u, v): u ^ v for u, v in combinations(range(n), 2)}
    seen, removed = {0}, []
    for v in range(1, n):
        if v in seen:
            continue
        cyc = [v, scale(v), scale(scale(v))]
        seen.update(cyc)
        if not removed:
            cyc.append(0)
        removed.extend(edge(x, y) for x, y in zip(cyc, cyc[1:] + cyc[:1]))
    assert max(Counter(C[e] for e in removed).values()) <= 2
    for e in removed:
        del C[e]
    a, b = 1, 4
    intact = []
    for u in range(n):
        square = {u, u ^ a, u ^ b, u ^ a ^ b}
        if u == min(square) and all(
            edge(x, x ^ col) in C for x in square for col in (a, b)
        ):
            intact.append(u)
    x, y = intact[:2]
    for u in (x, y):
        del C[edge(u, u ^ b)]
    used = palettes(n, C)
    requested = [s.copy() for s in used]
    for v in (x, y):
        assert a in used[v] and b not in used[v]
        requested[v].remove(a)
        requested[v].add(b)
    d, q = max(map(len, used)), n - 1
    assert q == d + 2 and max(q - len(s) for s in requested) <= 3
    assert all(
        sum(c not in s for s in requested) <= 8
        and sum(c in s for s in requested) % 2 == 0
        for c in range(1, n)
    )
    colorsub = adjacency(n, [e for e, c in C.items() if c in (a, b)])
    reached, stack = {x}, [x]
    while stack:
        for v in colorsub[stack.pop()] - reached:
            stack.append(v)
            reached.add(v)
    assert y not in reached and len(reached) == 4
    W = walks(adjacency(n, C), 3)
    assert min(min(row) for row in W) >= (n - 4) * (n - 8)
    # Explicit targets with even total supports but unequal sides.
    s = 10
    Q = set(range(s + 2))
    left = [Q - {2 * (v // 2), 2 * (v // 2) + 1} for v in range(s)]
    right = [v.copy() for v in left]
    for row in left[:2]:
        row.add(0)
        row.remove(s)
    assert all(len(row) == s for row in left + right)
    counts = [
        (sum(c in row for row in left), sum(c in row for row in right)) for c in Q
    ]
    assert all((a + b) % 2 == 0 and 2 * s - a - b <= 4 for a, b in counts)
    assert sum(a != b for a, b in counts) == 2
    # A given coloring with linear slack need not split into classes of size three.
    t = 30
    class_sizes = [1] * (9 * t // 5) + [t // 5, t]
    assert sum(class_sizes) == 3 * t and len(class_sizes) < 2 * t
    assert sum((j + 2) // 3 for j in class_sizes) > 2 * t + 2
    # Five equal independent parts, empty exterior, one name per group.
    t = 7
    rows = [(part, k) for part in range(5) for k in range(t)]
    groups = [[(part, 0), (part, 1)] for part in range(t - 2)]
    paired = {v for group in groups for v in group}
    groups += [[v] for v in rows if v not in paired]
    assert len(groups) == 4 * t + 2 and all(len({v[0] for v in g}) == 1 for g in groups)
    odd_columns = sum((len(rows) - len(g)) % 2 for g in groups)
    assert 2 * len(groups) - odd_columns > len(rows)
    return {
        "colors": q,
        "two_color_component_size": len(reached),
        "minimum_three_walks": min(map(min, W)),
        "unequal_shore_supports": sum(a != b for a, b in counts),
        "odd_columns_in_five_part_example": odd_columns,
    }


def odd_fractional():
    """Correct common-list weights exactly along the oriented triangles at each root."""
    # Cyclic coloring plants a feasible target; corrections start from uniform
    # edge mass and may use any permitted triangle, not the planted assignment.
    n = 15
    edges = set(combinations(range(n), 2)) - {(0, 1), (2, 3), (4, 5)}
    target = palettes(n, {e: sum(e) % n for e in edges})
    weights = {
        e: {
            c: F(1, len(target[e[0]] & target[e[1]]))
            for c in target[e[0]] & target[e[1]]
        }
        for e in edges
    }
    adj = adjacency(n, edges)
    residual = [
        {c: 1 - sum(weights[edge(v, u)].get(c, 0) for u in adj[v]) for c in target[v]}
        for v in range(n)
    ]
    assert any(any(row.values()) for row in residual)
    transfers = 0
    for v, row in enumerate(residual):
        assert sum(row.values()) == 0
        for i in sorted(row):
            for j in sorted(row):
                amount = min(-row[i], row[j])
                if amount <= 0:
                    continue
                ns = [u for u in adj[v] if {i, j} <= target[u]]
                triangles = [
                    (u, w)
                    for u in sorted(ns)
                    for w in sorted(ns)
                    if u != w and edge(u, w) in edges
                ]
                assert triangles and all((w, u) in triangles for u, w in triangles)
                share = amount / (2 * len(triangles))
                for u, w in triangles:
                    for e, sign in ((edge(v, u), 1), (edge(u, w), -1), (edge(w, v), 1)):
                        weights[e][i] -= sign * share
                        weights[e][j] += sign * share
                row[i] += amount
                row[j] -= amount
                transfers += 1
    assert all(
        sum(ws.values()) == 1 and min(ws.values()) > 0 for ws in weights.values()
    )
    for v in range(n):
        for c in target[v]:
            assert sum(weights[edge(v, u)].get(c, 0) for u in adj[v]) == 1
    return {"transfers": transfers, "all_edge_and_star_sums": 1}


def bipartite_fractional():
    """Apply three exact margin corrections on a rectangle with unequal shores."""
    # On a complete rectangle the length-three walk formula simplifies to
    # the two margin terms minus their common overall mean.
    s, t, q = 15, 14, 16
    planted = {(x, y): (x + y) % q for x in range(s) for y in range(t)}
    left = [{planted[x, y] for y in range(t)} for x in range(s)]
    right = [{planted[x, y] for x in range(s)} for y in range(t)]
    w = {
        (x, y): {c: F(1, len(left[x] & right[y])) for c in left[x] & right[y]}
        for x, y in planted
    }
    residuals = []
    for iteration in range(4):
        A = [
            [
                F(int(c in left[x])) - sum(w[x, y].get(c, 0) for y in range(t))
                for c in range(q)
            ]
            for x in range(s)
        ]
        B = [
            [
                F(int(c in right[y])) - sum(w[x, y].get(c, 0) for x in range(s))
                for c in range(q)
            ]
            for y in range(t)
        ]
        M = [sum(row[c] for row in A) for c in range(q)]
        assert M == [sum(row[c] for row in B) for c in range(q)]
        assert all(sum(row) == 0 for row in A + B)
        residuals.append(max(abs(v) for row in A + B for v in row))
        if iteration == 3:
            break
        for (x, y), kept in w.items():
            correction = [A[x][c] / t + B[y][c] / s - M[c] / (s * t) for c in range(q)]
            assert sum(correction) == 0
            redistributed = sum(
                v for c, v in enumerate(correction) if c not in kept
            ) / len(kept)
            for c in kept:
                kept[c] += correction[c] + redistributed
            assert sum(kept.values()) == 1 and min(kept.values()) > 0
    assert residuals[0] > 0 and all(2 * b < a for a, b in zip(residuals, residuals[1:]))
    return {
        "shore_sizes": [s, t],
        "residual_norms": [str(value) for value in residuals],
    }


def padded_power_of_two(n):
    return 1 << (max(2, n) - 1).bit_length()


def cell_set(rows):
    return {(x, i) for x, row in enumerate(rows) for i in row}


def board_route(start, goal):
    """Cube schedule. Round the half flow by orienting its odd entries."""
    n = len(start)
    assert n == len(goal) and n & (n - 1) == 0
    if n == 1:
        assert start == goal
        return [start]
    mid = n // 2
    arcs = []
    for k in range(mid):
        for side, state in enumerate((start, goal)):
            for col in sorted(state[k] | state[k + mid]):
                multiplicity = int(col in state[k]) + int(col in state[k + mid])
                pair, label = (side, k), (2, col)
                arcs.append(
                    (pair, label, multiplicity)
                    if side == 0
                    else (label, pair, multiplicity)
                )
    inc = defaultdict(set)
    sign = [0] * len(arcs)
    for j, (u, v, w) in enumerate(arcs):
        if w == 1:
            inc[u].add(j)
            inc[v].add(j)
    assert all(len(js) % 2 == 0 for js in inc.values())
    for source in inc:
        while inc[source]:
            node = source
            while inc[node]:
                j = min(inc[node])
                u, v, _ = arcs[j]
                inc[u].remove(j)
                inc[v].remove(j)
                sign[j] = 1 if node == u else -1
                node = v if node == u else u
            assert node == source
    middle = [[set() for _ in range(n)] for _ in range(2)]
    for j, (u, v, w) in enumerate(arcs):
        pair, label = (u, v) if u[0] == 0 else (v, u)
        lower = (w + sign[j]) // 2
        if lower:
            middle[pair[0]][pair[1]].add(label[1])
        if w - lower:
            middle[pair[0]][pair[1] + mid].add(label[1])
    for half in (slice(0, mid), slice(mid, n)):
        initial, target = (state[half] for state in middle)
        assert all(len(row) == len(start[0]) for row in initial + target)
        assert Counter(c for row in initial for c in row) == Counter(
            c for row in target for c in row
        )
    left = board_route(middle[0][:mid], middle[1][:mid])
    right = board_route(middle[0][mid:], middle[1][mid:])
    return [start] + [a + b for a, b in zip(left, right)] + [goal]


def complete_perm(inputs, outputs, n):
    """Initial and final occupied positions; choose a full routing bijection."""
    assert len(inputs) == len(outputs)
    unused_in = sorted(set(range(n)) - set(inputs))
    unused_out = sorted(set(range(n)) - set(outputs))
    init = [{i} for i in range(n)]
    target = [set() for _ in range(n)]
    for u, v in zip(list(inputs) + unused_in, list(outputs) + unused_out):
        target[v] = {u}
    return board_route(init, target)


class Inventory:
    """Numbered formal arcs, all eligible circuits and one chosen partition."""

    def __init__(self):
        self.arcs = []
        self.circuits = {}
        self.selected = set()
        self.old_count = 0

    def arc(self, u, v):
        self.arcs.append((u, v))
        return len(self.arcs) - 1

    def offer(self, ids, take):
        """Register a prospective circuit and optionally select it for this partition."""
        if any(i is None for i in ids):
            assert not take
            return
        assert len(set(ids)) == len(ids)
        assert all(
            self.arcs[i][1] == self.arcs[j][0] for i, j in zip(ids, ids[1:] + ids[:1])
        )
        key = tuple(sorted(ids))
        assert key not in self.circuits
        self.circuits[key] = tuple(ids)
        if take:
            self.selected.add(key)

    def verify(self, active):
        counts = Counter(i for c in self.selected for i in c)
        assert counts == Counter(
            list(active) + list(range(self.old_count, len(self.arcs)))
        )
        membership = Counter(i for c in self.circuits for i in c)
        assert max(membership.values()) <= 5
        assert all(len(c) in (2, 4, 5) for c in self.circuits)


def cube_bits(n):
    bits = [1 << i for i in reversed(range(n.bit_length() - 1))]
    return bits + bits[::-1]


def link_router(reg, u, g, left, right):
    n = padded_power_of_two(max(len(left), len(right)))
    starts = [j for j, (_, active) in enumerate(left) if active]
    ends = [j for j, (_, active) in enumerate(right) if active]
    path = complete_perm(starts, ends, n)
    ins = [t[0] for t in left] + [None] * (n - len(left))
    active_tokens = set(starts)
    for step, bit in enumerate(cube_bits(n)):
        if step == len(path) - 2:
            outs = [t[0] for t in right] + [None] * (n - len(right))
        else:
            outs = [reg.arc(g, u) for _ in range(n)]
        for i in range(n):
            token = next(iter(path[step][i]))
            for j in (i, i ^ bit):
                reg.offer(
                    [ins[i], outs[j]],
                    token in active_tokens and token in path[step + 1][j],
                )
        if step != len(path) - 2:
            ins = [reg.arc(u, g) for _ in range(n)]
            for j in range(n):
                reg.offer([outs[j], ins[j]], not (active_tokens & path[step + 1][j]))


def intermediate_ports(reg, keys, occupied):
    incoming, outgoing = {}, {}
    for x, i in sorted(keys):
        at = (x, i)
        incoming[at] = reg.arc(("col", i), ("grp", x))
        outgoing[at] = reg.arc(("grp", x), ("col", i))
        reg.offer([incoming[at], outgoing[at]], at not in occupied)
    return incoming, outgoing


def transition(reg, ins, outs, before, after, rows, columns):
    for at in sorted(set(ins) & set(outs)):
        reg.offer([ins[at], outs[at]], at in before and at in after)
    for x, y in rows:
        for i, j in columns:
            for a, b in ((i, j), (j, i)):
                k0, k1, k2, k3 = (x, a), (y, a), (y, b), (x, b)
                reg.offer(
                    [ins.get(k0), outs.get(k1), ins.get(k2), outs.get(k3)],
                    k0 in before - after
                    and k2 in before - after
                    and k1 in after - before
                    and k3 in after - before,
                )


def primary_router(reg, ins, outs, first, last, r):
    n = len(first)
    p = 2 * r
    for x in range(n):
        assert len(first[x]) == len(last[x])
        extra = r - len(first[x])
        for j in range(r):
            i = r + j
            plus = reg.arc(("grp", x), ("col", i))
            minus = reg.arc(("col", i), ("grp", x))
            ins[x, i], outs[x, i] = plus, minus
            reg.offer([plus, minus], j >= extra)
            if j < extra:
                first[x].add(i)
                last[x].add(i)
    route = board_route(first, last)
    width = padded_power_of_two(2 * p)
    primary_keys = set(product(range(n), range(p)))
    keys = set(product(range(n), range(p + width)))
    buf = list(range(p, p + width))
    for step, bit in enumerate(cube_bits(n)):
        pairs = [(x, x ^ bit) for x in range(n) if not (x & bit)]
        start, goal = cell_set(route[step]), cell_set(route[step + 1])
        if step == len(route) - 2:
            terminal = outs.copy()
        else:
            terminal, new_ins = intermediate_ports(reg, primary_keys, goal)
        input_cells = ins.copy()
        base_buffers = set()
        for x, y in pairs:
            for j, i in enumerate(buf):
                row = y if j < p else x
                base_buffers.add((row, i))
                input_cells[row, i] = reg.arc(("grp", row), ("col", i))
                terminal[row, i] = reg.arc(("col", i), ("grp", row))
        current = start | base_buffers
        stages = []
        for down in (True, False):
            changes = set()
            cols = [(j, buf[j if down else p + j]) for j in range(p)]
            for x, y in pairs:
                a, b = (x, y) if down else (y, x)
                for j, z in cols:
                    if (a, j) in start - goal and (b, j) in goal - start:
                        assert {(a, j), (b, z)} <= current
                        changes.update(((a, j), (b, j), (a, z), (b, z)))
            current = current ^ changes
            stages.append((cols, current))
        assert current & primary_keys == goal
        flag_routes = []
        for x, y in pairs:
            begin = [j for j, i in enumerate(buf) if (x, i) in current]
            end = [j for j, i in enumerate(buf) if (x, i) in base_buffers]
            flag_routes.append((set(begin), complete_perm(begin, end, width)))
        for j, bbit in enumerate(cube_bits(width)):
            state = set(goal)
            for (x, y), (tokens, flights) in zip(pairs, flag_routes):
                for h, i in enumerate(buf):
                    row = x if tokens & flights[j + 1][h] else y
                    state.add((row, i))
            cols = [
                (buf[index], buf[index ^ bbit])
                for index in range(width)
                if not (index & bbit)
            ]
            stages.append((cols, state))
        assert stages[-1][1] == goal | base_buffers
        before = start | base_buffers
        for j, (cols, after) in enumerate(stages):
            if j == len(stages) - 1:
                output_cells = terminal
            else:
                output_cells, next_input = intermediate_ports(reg, keys, after)
            transition(reg, input_cells, output_cells, before, after, pairs, cols)
            if j != len(stages) - 1:
                input_cells = next_input
            before = after
        if step != len(route) - 2:
            ins = new_ins


def formal_inventory(arcs, selected, buckets):
    reg = Inventory()
    for u, v, i in arcs:
        reg.arc(("old", u), ("old", v))
    reg.old_count = len(arcs)
    r = 1 + max(i for _, _, i in arcs)
    n = max(buckets) + 1
    ins, outs = {}, {}
    first, last = [set() for _ in range(n)], [set() for _ in range(n)]
    tail, head = defaultdict(list), defaultdict(list)
    for eid, (u, v, i) in enumerate(arcs):
        x, y = buckets[u], buckets[v]
        cycle = [("old", v), ("grp", y), ("col", i), ("grp", x), ("old", u)]
        use = eid in selected
        forward, rev = [], []
        for s, t in zip(cycle, cycle[1:]):
            f, b = reg.arc(s, t), reg.arc(t, s)
            forward.append(f)
            rev.append(b)
            reg.offer([f, b], not use)
        reg.offer([eid] + forward, use)
        head[v].append((rev[0], use))
        tail[u].append((rev[3], use))
        assert (x, i) not in ins and (y, i) not in outs
        ins[x, i], outs[y, i] = rev[2], rev[1]
        if use:
            first[x].add(i)
            last[y].add(i)
    for u, g in enumerate(buckets):
        link_router(reg, ("old", u), ("grp", g), tail[u], head[u])
    primary_router(reg, ins, outs, first, last, r)
    reg.verify(selected)
    return reg


def physical_template(reg, old_roles, alternatives=()):
    """Embed one entire inventory with private free rows; verify both states of
    every gadget, including real matching edges with different endpoint colors."""
    next_row = max(v for role, v in old_roles if role != "C") + 1
    next_c = min([v for role, v in old_roles if role == "C"] + [-1]) - 1
    mapped = {("old", i): r for i, r in enumerate(old_roles)}
    # Exercise the case where a new formal vertex maps to an old color.
    mapped["grp", 0] = ("C", next(v for role, v in old_roles if role == "C"))

    def row():
        nonlocal next_row
        v = next_row
        next_row += 1
        return v

    def color():
        nonlocal next_c
        c = next_c
        next_c -= 1
        return c

    trails, physical, auxiliary = [], set(), set()
    for j, (u, v) in enumerate(reg.arcs):
        for key in (u, v):
            if key not in mapped:
                mapped[key] = ("C", color())
        ru, x = mapped[u]
        rv, y = mapped[v]
        if j < reg.old_count:
            path = [x, y]
        else:
            prefix = [x] + (
                [row(), color()] if ru == "A" else [color()] if ru == "B" else []
            )
            suffix = (
                [color(), row()] if rv == "B" else [color()] if rv == "A" else []
            ) + [y]
            path = prefix + [row(), row()] + suffix
        edges = [edge(a, b) for a, b in zip(path, path[1:])]
        assert len(set(edges)) == len(edges)
        if j >= reg.old_count:
            assert not (set(edges) & physical)
            auxiliary.update(edges)
        physical.update(edges)
        trails.append(path)
    all_private, shells = set(), {}

    def triangle(x, y, c):
        return (edge(x, y), edge(x, c), edge(y, c))

    for ids in reg.circuits.values():
        trail = [val for i in ids for val in trails[i][:-1]]
        rows = [v for v in trail if v >= 0]
        assert len(rows) == len(set(rows))
        shell = {edge(a, b) for a, b in zip(trail, trail[1:] + trail[:1])}
        shells[tuple(sorted(ids))] = shell
        common = color()
        before, after = [], []
        for j, c in enumerate(trail):
            if c >= 0:
                y = trail[(j + 1) % len(trail)]
                if y >= 0:
                    after.extend(triangle(c, y, common))
                continue
            x, y = trail[j - 1], trail[(j + 1) % len(trail)]
            assert x != y and min(x, y) >= 0
            a, b = row(), row()
            for k, (left, right) in enumerate(((x, a), (a, b), (b, y))):
                before.extend(triangle(left, right, c if k % 2 else common))
                after.extend(triangle(left, right, common if k % 2 else c))
        private = set(before)
        assert len(private) == len(before) and len(set(after)) == len(after)
        assert private | shell == set(after)
        assert not (private & physical) and not (private & all_private)
        all_private.update(private)
    for selection in (reg,) + tuple(alternatives):
        assert selection.arcs == reg.arcs and selection.circuits == reg.circuits
        active = [i for c in selection.selected for i in c if i < reg.old_count]
        old_edges = {edge(*trails[i]) for i in active}
        assert len(old_edges) == len(active)
        covered = all_private.copy()
        for c in selection.selected:
            assert not (covered & shells[c])
            covered.update(shells[c])
        assert covered == all_private | auxiliary | old_edges
    return len(all_private), len(reg.circuits)


def network_checks():
    # Route reproducible exchanges of individual labels on several cube sizes.
    rng = Random(7826)
    for n in (2, 4, 8):
        for _ in range(16):
            first = [set(rng.sample(range(9), 4)) for _ in range(n)]
            last = [s.copy() for s in first]
            for _ in range(20):
                a, b = rng.sample(range(n), 2)
                x, y = sorted(last[a] - last[b]), sorted(last[b] - last[a])
                if x and y:
                    i, j = rng.choice(x), rng.choice(y)
                    last[a] ^= {i, j}
                    last[b] ^= {i, j}
            stages = board_route(first, last)
            assert stages[0] == first and stages[-1] == last
            for bit, a, b in zip(cube_bits(n), stages, stages[1:]):
                for x in range(n):
                    y = x ^ bit
                    assert len(b[x]) == 4
                    assert Counter(a[x]) + Counter(a[y]) == Counter(b[x]) + Counter(
                        b[y]
                    )
    arcs = [(u, v, (v - u) % 3 - 1) for u in range(3) for v in range(3) if u != v]
    canonical = None
    count = squares = 0
    for mask in range(1 << len(arcs)):
        active = {i for i in range(len(arcs)) if mask >> i & 1}
        if Counter(arcs[i][0] for i in active) != Counter(arcs[i][1] for i in active):
            continue
        reg = formal_inventory(arcs, active, [0, 1, 2, 3])
        if canonical is None:
            canonical = reg
        else:
            assert reg.arcs == canonical.arcs and reg.circuits == canonical.circuits
        count += 1
        squares += sum(len(c) == 4 for c in reg.selected)
    assert count > 2 and squares > 0
    triangle_arcs = [(0, 1, 0), (1, 2, 0), (2, 0, 1)]
    empty = formal_inventory(triangle_arcs, set(), [0, 1, 0])
    full = formal_inventory(triangle_arcs, {0, 1, 2}, [0, 1, 0])
    assert empty.arcs == full.arcs and empty.circuits == full.circuits
    physical_edges, circuits = physical_template(
        full, [("A", 0), ("B", 1), ("C", -1)], (empty,)
    )
    # Each of one real edge and two real requests has both directed lifts.
    mult = [(0, 3), (2, 1), (1, 4), (4, 0), (3, 4), (4, 2)]
    buckets = [0, 1, 1, 0, 0]
    tail_labels, head_labels = defaultdict(set), defaultdict(set)
    lifted = []
    for u, v in mult:
        blocked = tail_labels[buckets[u]] | head_labels[buckets[v]]
        i = next(c for c in range(len(mult)) if c not in blocked)
        lifted.append((u, v, i))
        tail_labels[buckets[u]].add(i)
        head_labels[buckets[v]].add(i)
    forms = [
        formal_inventory(lifted, sel, buckets) for sel in (set(), {0, 3, 4}, {1, 2, 5})
    ]
    e2, c2 = physical_template(
        forms[0], [("A", 0), ("B", 0), ("A", 1), ("B", 1), ("C", -1)], forms[1:]
    )
    return {
        "balanced_selections_on_one_inventory": count,
        "physical_gadgets": circuits + c2,
        "private_edges": physical_edges + e2,
        "square_exchanges_selected": squares,
    }


def lifted_balanced_subgraphs():
    n = 3
    pool = list(combinations(range(n), 2)) + [
        (v, c) for v in range(n) for c in (-1, -2)
    ]
    done = 0
    for flags in product((0, 1), repeat=len(pool)):
        subset = [e for e, on in zip(pool, flags) if on]
        real, requests = defaultdict(list), defaultdict(list)
        for i, (a, b) in enumerate(subset):
            for v in (a, b):
                (real if b >= 0 else requests)[v].append(i)
        if any(len(real[v]) != len(requests[v]) for v in range(n)):
            continue
        if any(len(requests[c]) % 2 for c in (-1, -2)):
            continue
        turns = {}
        for v in list(range(n)) + [-1, -2]:
            a, b = (
                (real[v], requests[v])
                if v >= 0
                else (requests[v][::2], requests[v][1::2])
            )
            for i, j in zip(a, b):
                turns[v, i], turns[v, j] = j, i
        remaining = set(range(len(subset)))
        balance = Counter()
        while remaining:
            i = next(i for i in sorted(remaining) if min(subset[i]) >= 0)
            v = subset[i][0]
            while i in remaining:
                remaining.remove(i)
                a, b = subset[i]
                w = b if v == a else a
                if min(v, w) >= 0:
                    tail, head = ("A", v), ("B", w)
                elif v < 0:
                    tail, head = ("C", v), ("A", w)
                else:
                    tail, head = ("B", v), ("C", w)
                balance[tail] += 1
                balance[head] -= 1
                v, i = w, turns[w, i]
        assert not any(balance.values())
        done += 1
    return {"augmented_edges": len(pool), "balanced_subsets": done}


def regular_and_boundary():
    cases = 0
    for n in range(2, 6):
        es = list(combinations(range(n), 2))
        for mask in range(1 << len(es)):
            chosen = [e for j, e in enumerate(es) if mask >> j & 1]
            adj = adjacency(n, chosen)
            d = max(map(len, adj))
            needs = [d - len(s) for s in adj] + [d] * d
            right = needs.copy()
            width = n + d
            lifted = list(chosen) + [(a + width, b + width) for a, b in chosen]
            for u in sorted(range(width), key=lambda j: -needs[j]):
                for v in sorted(range(width), key=lambda j: -right[j])[: needs[u]]:
                    assert right[v] > 0
                    right[v] -= 1
                    lifted.append((u, width + v))
            assert not any(right)
            done = adjacency(2 * width, lifted)
            assert all(len(s) == d for s in done)
            assert all(done[v] & set(range(n)) == adj[v] for v in range(n))
            cases += 1
    # Reserve an original nonneighbor even when the marker owner sees most rows.
    d = 61
    original = set(range(d))
    seen_by_exception = set(range(56))
    prior_specials, edge_column = {56}, {57, 58}
    candidates = original - seen_by_exception - prior_specials - edge_column
    assert len(seen_by_exception) > 0.85 * d and candidates == {59, 60}
    return {"regularizations": cases, "remaining_marker_candidates": sorted(candidates)}


def critical_and_bipartite_walks():
    """Count length-three walks, and isolate both extremal bipartite modes."""
    ordinary_cases = 0
    n = 8
    pairs = list(zip(range(0, n, 2), range(1, n, 2)))
    for mask in range(1 << len(pairs)):
        omitted = {pair for bit, pair in enumerate(pairs) if mask & (1 << bit)}
        adj = adjacency(n, set(combinations(range(n), 2)) - omitted)
        mu = max(n - len(neighbors) for neighbors in adj)
        matrix = walks(adj, 3)
        for u, v in product(range(n), repeat=2):
            assert matrix[u][v] >= len(adj[u]) * (len(adj[v]) - mu)
        ordinary_cases += 1

    left, right = 6, 7
    bipartite_cases = 0
    for mask in range(1 << left):
        edges = [
            (u, left + v)
            for u, v in product(range(left), range(right))
            if u != v or not mask & (1 << u)
        ]
        adj = adjacency(left + right, edges)
        mu = max((right if v < left else left) - len(row) for v, row in enumerate(adj))
        matrix = walks(adj, 3)
        for u, v in product(range(left), range(left, left + right)):
            assert matrix[u][v] >= len(adj[u]) * (len(adj[v]) - mu)
            assert matrix[v][u] >= len(adj[v]) * (len(adj[u]) - mu)
        bipartite_cases += 1

    # On the crown graph the off-diagonal adjacency block is J-I. Its
    # constant vectors give the two extremal modes; on mean-zero vectors
    # the block is -I. Across the shores the odd extremal contribution is 1/s.
    s = 7
    d = s - 1
    adj = adjacency(
        2 * s, [(u, s + v) for u, v in product(range(s), repeat=2) if u != v]
    )
    for length in (3, 5, 7):
        matrix = walks(adj, length)
        for u, v in product(range(s), range(s, 2 * s)):
            normalized = F(matrix[u][v], d**length)
            assert matrix[u][v] > 0
            assert abs(normalized - F(1, s)) <= F(1, d) ** (length - 2) / d
    return {
        "ordinary_graphs": ordinary_cases,
        "unequal_shore_graphs": bipartite_cases,
        "crown_shore_size": s,
        "odd_lengths": [3, 5, 7],
    }


def switch_linked_paths(colors, groups, start_group, first, second):
    """Switch the chain starting at an unpaired end in the discrepant group."""
    incident = defaultdict(list)
    for e, color in sorted(colors.items()):
        if color in (first, second):
            for v in e:
                incident[v].append(e)

    paths = {}
    for start in sorted(v for v, edges in incident.items() if len(edges) == 1):
        if start in paths:
            continue
        current = start
        path = []
        while True:
            successors = [e for e in incident[current] if not path or e != path[-1]]
            if not successors:
                break
            (e,) = successors
            path.append(e)
            u, v = e
            current = v if u == current else u
        paths[start] = (current, path)
        paths[current] = (start, path)

    links = {}
    for group in groups:
        ends = sorted(group.intersection(paths))
        positive = [v for v in ends if colors[incident[v][0]] == first]
        negative = [v for v in ends if colors[incident[v][0]] == second]
        for u, v in zip(positive, negative):
            links[u], links[v] = v, u

    current = min(v for v in groups[start_group] if v in paths and v not in links)
    used = set()
    while True:
        end, path = paths[current]
        for e in path:
            assert e not in used
            used.add(e)
            colors[e] = second if colors[e] == first else first
        if end not in links:
            return end
        current = links[end]


def balance_fixture(n, colors, groups, q):
    def counts():
        used = palettes(n, colors)
        return [
            [sum(c in used[v] for v in group) for c in range(q)] for group in groups
        ]

    history = []
    rows = counts()
    while True:
        choice = next(
            (
                (i, c, k)
                for i, row in enumerate(rows)
                for c, k in combinations(range(q), 2)
                if abs(row[c] - row[k]) >= 3
            ),
            None,
        )
        if choice is None:
            return history
        i, first, second = choice
        end = switch_linked_paths(colors, groups, i, first, second)
        history.append((abs(rows[i][first] - rows[i][second]), end))
        updated = counts()
        assert sum(v * v for row in updated for v in row) < sum(
            v * v for row in rows for v in row
        )
        rows = updated


def simultaneous_balancing():
    # Both free ends of the switched path are in the same group at discrepancy three.
    groups = [{0, 1, 2}]
    assert balance_fixture(4, {(0, 1): 0, (2, 3): 0}, groups, 2) == [(3, 1)]
    # The end at 3 links to 4 in the second group; the far end at 7 is unmarked.
    edges = {(0, 3): 0, (1, 5): 0, (2, 6): 0, (4, 7): 1}
    assert balance_fixture(8, edges, [groups[0], {3, 4}], 2) == [(3, 7)]

    rng = Random(20931)
    total_switches = 0
    for _ in range(80):
        n, q = 28, 5
        vertices = list(range(n))
        colors = {}
        for c in range(q):
            rng.shuffle(vertices)
            for u, v in zip(vertices[::2], vertices[1::2]):
                e = edge(u, v)
                if e not in colors and rng.randrange(4):
                    colors[e] = c
        rng.shuffle(vertices)
        groups = [set(vertices[j : j + 6]) for j in range(0, 24, 6)]
        total_switches += len(balance_fixture(n, colors, groups, q))
        used = palettes(n, colors)
        for group in groups:
            column = [sum(c in used[v] for v in group) for c in range(q)]
            assert max(column) - min(column) <= 2
    assert total_switches > 0
    return {
        "random_fixtures": 80,
        "random_chain_switches": total_switches,
        "same_group_discrepancy_three": True,
        "linked_chain_with_unmarked_end": True,
    }


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled (omit -O).")
    began = time.perf_counter()
    tests = (
        regular_and_boundary,
        glued_certificates,
        simultaneous_balancing,
        critical_and_bipartite_walks,
        switch_certificates,
        spectrum_and_walks,
        hall_and_spares,
        shore_slots,
        obstructions,
        odd_fractional,
        bipartite_fractional,
        lifted_balanced_subgraphs,
        network_checks,
    )
    checks = {}
    for test in tests:
        checks[test.__name__] = test()
        print(f"PASS {test.__name__}")

    destination = Path(__file__).resolve().parents[1] / "verification" / "summary.json"
    result = {"status": "PASS", "test_groups": len(tests), "checks": checks}
    destination.parent.mkdir(exist_ok=True)
    stream = NamedTemporaryFile(
        mode="w", encoding="utf-8", newline="\n", dir=destination.parent, delete=False
    )
    pending = Path(stream.name)
    try:
        with stream:
            json.dump(result, stream, indent=2, sort_keys=True)
            stream.write("\n")
        pending.chmod(0o644)
        pending.replace(destination)
    finally:
        pending.unlink(missing_ok=True)

    elapsed = time.perf_counter() - began
    metrics = f"{elapsed:.3f} s"
    try:
        import resource
    except ImportError:
        pass
    else:
        peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        mib = peak / (1024**2 if sys.platform == "darwin" else 1024)
        metrics += f", {mib:.2f} MiB peak RSS"
    print(f"PASS {len(tests)} groups ({metrics}, OMP_NUM_THREADS=1)")


if __name__ == "__main__":
    main()
