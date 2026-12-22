"""
Network Reliability – Project Part C
Finding the most important edges of a network with the BIM-spectrum
(Birnbaum Importance Measure spectrum), for the dodecahedron network
(20 reliable nodes, 30 unreliable edges, undirected).

UP criterion: Terminal Connectivity – all terminals are in the same
connected component of the subgraph of UP edges.

Authors: Kobi Loya, Roman Vikhman
"""
import math
import random

# ---------------------------------------------------------------------------
# 1. The network (Figure 4.2 – the dodecahedron network, as in Parts A and B)
#    EDGES[i-1] = (u, v) for edge number i, exactly as numbered in the figure
# ---------------------------------------------------------------------------
EDGES = [
    (1, 2),   # 1
    (2, 3),   # 2
    (3, 4),   # 3
    (4, 5),   # 4
    (5, 1),   # 5
    (6, 7),   # 6
    (7, 8),   # 7
    (8, 9),   # 8
    (9, 10),  # 9
    (10, 11), # 10
    (11, 12), # 11
    (12, 13), # 12
    (13, 14), # 13
    (14, 15), # 14
    (15, 6),  # 15
    (16, 17), # 16
    (17, 18), # 17
    (18, 19), # 18
    (19, 20), # 19
    (20, 16), # 20
    (15, 16), # 21
    (7, 17),  # 22
    (9, 18),  # 23
    (11, 19), # 24
    (13, 20), # 25
    (1, 8),   # 26
    (2, 10),  # 27
    (3, 12),  # 28
    (4, 14),  # 29
    (5, 6),   # 30
]
N_NODES = 20
N_EDGES = len(EDGES)                 # n = 30
TERMINALS = (4, 10, 17)              # T1, T2, T3 – as given by the lecturer

M_VALUES = [1000, 10000]             # sections (1), (2)
M_BIM = 10000                        # section (4): BIMs from the M=10000 spectrum
M_CMC = 10000                        # section (5): CMC sample size
P_VALUES = [0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
N_GROUPS = 3                         # section (3): 3-4 importance groups


# ---------------------------------------------------------------------------
# 2. Disjoint Set Structure (Union-Find) with path compression + union by rank
# ---------------------------------------------------------------------------
class DSS:
    def __init__(self, n):
        self.parent = list(range(n + 1))   # nodes are 1..n
        self.rank = [0] * (n + 1)

    def find(self, x):
        root = x
        while self.parent[root] != root:
            root = self.parent[root]
        while self.parent[x] != root:       # path compression
            self.parent[x], x = root, self.parent[x]
        return root

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return
        if self.rank[ra] < self.rank[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        if self.rank[ra] == self.rank[rb]:
            self.rank[ra] += 1


def terminals_connected(dss, terminals):
    root = dss.find(terminals[0])
    return all(dss.find(t) == root for t in terminals[1:])


# ---------------------------------------------------------------------------
# 3. Section (1): Cumulative Destruction Spectrum  F_i = f_1 + ... + f_i
#
#    Edges fail one by one in a random order.  The destruction anchor r is the
#    position of the failure that turns the network DOWN (found, as in Part B,
#    by adding the edges back from the end with DSS).  f_i = P(r = i).
# ---------------------------------------------------------------------------
def destruction_anchor(perm, edges=EDGES, n_nodes=N_NODES, terminals=TERMINALS):
    dss = DSS(n_nodes)
    for r in range(len(perm), 0, -1):            # add e_n, e_(n-1), ..., e_1
        u, v = edges[perm[r - 1]]
        dss.union(u, v)
        if terminals_connected(dss, terminals):
            return r
    raise ValueError("network is DOWN even when all edges are up")


def cumulative_d_spectrum(M, rng, edges=EDGES):
    """Returns F_1..F_n (list index 0 = F_1)."""
    n = len(edges)
    counts = [0] * n
    perm = list(range(n))
    for _ in range(M):
        rng.shuffle(perm)
        counts[destruction_anchor(perm, edges) - 1] += 1
    F, s = [], 0
    for c in counts:
        s += c
        F.append(s / M)
    return F


# ---------------------------------------------------------------------------
# 4. Section (2): Cumulative C*-spectrum (y_i) and Cumulative BIM-spectrum (z_ij)
#
#    Construction process: all edges start DOWN and come UP one by one in the
#    order of a random permutation.  The construction anchor r is the first
#    position at which the terminals become connected.
#      a_i  += 1  for every i >= r                 (the network is UP with i edges)
#      b_ij += 1  for every i >= r and every edge j among the first i
#    Estimates (as fractions of all n! permutations):
#      y_i  = a_i / M  = P(the first i edges make the network UP)
#      z_ij = b_ij / M = P(the first i edges make it UP and edge j is among them)
#    (The lecture's Y_i, Z_ij are these numbers times n!.)
#    Edge perm[k] is UP from position k+1 on, so it is counted in b_ij for every
#    i >= max(r, k+1): one difference-array entry per edge, summed at the end.
# ---------------------------------------------------------------------------
def construction_anchor(perm, edges=EDGES, n_nodes=N_NODES, terminals=TERMINALS):
    dss = DSS(n_nodes)
    for r, e in enumerate(perm, 1):              # add e_1, e_2, ...
        u, v = edges[e]
        dss.union(u, v)
        if terminals_connected(dss, terminals):
            return r
    raise ValueError("network is DOWN even when all edges are up")


def bim_spectrum(M, rng, edges=EDGES):
    """Returns (y, z): y[i-1] = y_i, z[i-1][j-1] = z_ij, i, j = 1..n."""
    n = len(edges)
    a = [0] * (n + 2)                    # a[i] : start counts (difference array)
    b = [[0] * n for _ in range(n + 2)]  # b[i][j] : start counts (difference array)
    perm = list(range(n))
    for _ in range(M):
        rng.shuffle(perm)
        r = construction_anchor(perm, edges)
        a[r] += 1
        for k, e in enumerate(perm):
            b[max(r, k + 1)][e] += 1
    y, z = [], []
    run_a, run_b = 0, [0] * n
    for i in range(1, n + 1):            # prefix sums turn starts into counts
        run_a += a[i]
        run_b = [s + d for s, d in zip(run_b, b[i])]
        y.append(run_a / M)
        z.append([c / M for c in run_b])
    return y, z


# ---------------------------------------------------------------------------
# 5. Section (3): ranking the edges by the Cumulative BIM-spectrum
#
#    Edge j is more important than edge k when z_ij >= z_ik for the values of i
#    (it appears more often in the sets that make the network UP).  One number
#    per edge sums its column:  S_j = z_1j + ... + z_nj.
#    The sorted S_j are split into N_GROUPS groups by the optimal 1-D partition
#    (smallest total within-group squared deviation, "natural breaks").
# ---------------------------------------------------------------------------
def importance_scores(z):
    n = len(z)
    return [sum(z[i][j] for i in range(n)) for j in range(n)]


def natural_breaks(values, k):
    """Split values (sorted descending) into k consecutive groups, minimal SSE.
    Returns a list of k lists of indices into `values`."""
    order = sorted(range(len(values)), key=lambda j: -values[j])
    v = [values[j] for j in order]
    m = len(v)

    def sse(lo, hi):                     # v[lo:hi]
        part = v[lo:hi]
        mean = sum(part) / len(part)
        return sum((x - mean) ** 2 for x in part)

    INF = float("inf")
    cost = [[INF] * (m + 1) for _ in range(k + 1)]
    cut = [[0] * (m + 1) for _ in range(k + 1)]
    cost[0][0] = 0.0
    for g in range(1, k + 1):
        for hi in range(g, m + 1):
            for lo in range(g - 1, hi):
                c = cost[g - 1][lo] + sse(lo, hi)
                if c < cost[g][hi]:
                    cost[g][hi], cut[g][hi] = c, lo
    groups, hi = [], m
    for g in range(k, 0, -1):
        lo = cut[g][hi]
        groups.append(order[lo:hi])
        hi = lo
    return groups[::-1]


# ---------------------------------------------------------------------------
# 6. Section (4): BIM and gain in reliability from the spectrum
#
#    R(p)    = sum_i C(n,i) y_i p^i q^(n-i)
#    BIM_j   = sum_i C(n,i) [ z_ij p^(i-1) q^(n-i) - (y_i - z_ij) p^i q^(n-i-1) ]
#    R(p_j=1) = sum_i C(n,i) z_ij p^(i-1) q^(n-i)
#    Gain_j  = R(p_j=1) - R(p) = q * BIM_j   (edge j replaced by an edge with p=1)
# ---------------------------------------------------------------------------
def reliability(y, p):
    n, q = len(y), 1 - p
    return sum(math.comb(n, i) * y[i - 1] * p ** i * q ** (n - i) for i in range(1, n + 1))


def bim(y, z, j, p):
    n, q = len(y), 1 - p
    total = 0.0
    for i in range(1, n + 1):
        zij, c = z[i - 1][j], math.comb(n, i)
        total += c * zij * p ** (i - 1) * q ** (n - i)
        if i < n:                        # y_n - z_nj = 0
            total -= c * (y[i - 1] - zij) * p ** i * q ** (n - i - 1)
    return total


def reliability_edge_up(z, j, p):
    n, q = len(z), 1 - p
    return sum(math.comb(n, i) * z[i - 1][j] * p ** (i - 1) * q ** (n - i)
               for i in range(1, n + 1))


# ---------------------------------------------------------------------------
# 7. Section (5): gain in reliability by Crude Monte Carlo
#
#    Each trial draws one network state; the network is checked twice: as drawn
#    and with edge j forced UP.  Gain_j = P(UP with j forced UP) - P(UP)
#    = fraction of trials where forcing edge j UP turns the network UP.
#    The same states are used for all edges (common random numbers).
# ---------------------------------------------------------------------------
def network_is_up(state, edges=EDGES, n_nodes=N_NODES, terminals=TERMINALS):
    dss = DSS(n_nodes)
    for (u, v), up in zip(edges, state):
        if up:
            dss.union(u, v)
    return terminals_connected(dss, terminals)


def cmc_gain(edge_ids, p, M, rng, edges=EDGES):
    gains = [0] * len(edge_ids)
    for _ in range(M):
        state = [rng.random() <= p for _ in edges]
        if network_is_up(state, edges):
            continue                     # already UP: no gain from any edge
        for g, j in enumerate(edge_ids):
            if not state[j]:
                state[j] = True
                if network_is_up(state, edges):
                    gains[g] += 1
                state[j] = False
    return [c / M for c in gains]


# ---------------------------------------------------------------------------
# 8. Run all sections and print Tables 1-4
# ---------------------------------------------------------------------------
def main(seed=2026):
    rng = random.Random(seed)
    n = N_EDGES
    print(f"Terminals: T1={TERMINALS[0]}, T2={TERMINALS[1]}, T3={TERMINALS[2]}")
    print(f"n = {n} edges, seed = {seed}")

    # (1) Cumulative D-spectra
    F = {M: cumulative_d_spectrum(M, rng) for M in M_VALUES}
    print("\nTable 1 – Cumulative Destruction Spectra")
    print(f"{'i':>3} | " + " | ".join(f"{'M=' + str(M):>9}" for M in M_VALUES))
    print(f"{'':>3} | " + " | ".join(f"{'F_i':>9}" for _ in M_VALUES) + "\n" + "-" * 27)
    for i in range(1, n + 1):
        print(f"{i:>3} | " + " | ".join(f"{F[M][i - 1]:>9.5f}" for M in M_VALUES))

    # (2) Cumulative BIM-spectra (and the cumulative C*-spectrum y_i)
    spec = {M: bim_spectrum(M, rng) for M in M_VALUES}

    # (3) importance groups, ranked by the M=10000 spectrum
    y, z = spec[M_BIM]
    S = importance_scores(z)
    groups = natural_breaks(S, N_GROUPS)
    print(f"\nEdge importance by the Cumulative BIM-spectrum (M={M_BIM}),"
          f" S_j = z_1j + ... + z_nj, {N_GROUPS} groups")
    for g, members in enumerate(groups, 1):
        print(f"Group {g} ({len(members)} edges): " + ", ".join(
            f"e{j + 1}{EDGES[j]} S={S[j]:.4f}" for j in members))
    ranked = [j for members in groups for j in members]
    chosen = ranked[:2] + ranked[-2:]             # edges a, b (top 2), c, d (bottom 2)
    names = "abcd"
    print("Chosen edges: " + ", ".join(
        f"{names[g]} = e{j + 1}{EDGES[j]}" for g, j in enumerate(chosen)))

    print("\nTable 2 – Cumulative BIM Spectra  z_ij")
    head = " | ".join(f"{'edge ' + names[g] + ' (e' + str(j + 1) + ')':^19}"
                      for g, j in enumerate(chosen))
    print(f"{'i':>3} | {head}")
    print(f"{'':>3} | " + " | ".join(f"{'M=1000':>8}  {'M=10000':>8}" for _ in chosen))
    print("-" * 92)
    for i in range(1, n + 1):
        print(f"{i:>3} | " + " | ".join(
            f"{spec[1000][1][i - 1][j]:>8.4f}  {spec[10000][1][i - 1][j]:>8.4f}"
            for j in chosen))

    # (4) BIMs and gain in reliability from the spectrum (M=10000)
    print(f"\nTable 3 – BIMs and Gain in Reliability (spectrum, M={M_BIM})")
    print(f"{'p':>4} | " + " | ".join(
        f"{'BIM ' + names[g]:>8} {'Gain ' + names[g]:>8}" for g in range(4)) + f" | {'R(p)':>8}")
    print("-" * 90)
    for p in P_VALUES:
        cells = []
        for j in chosen:
            gain = reliability_edge_up(z, j, p) - reliability(y, p)
            cells.append(f"{bim(y, z, j, p):>8.5f} {gain:>8.5f}")
        print(f"{p:>4} | " + " | ".join(cells) + f" | {reliability(y, p):>8.5f}")

    # (5) gain in reliability by CMC
    print(f"\nTable 4 – Gain in Reliability by means of CMC (M={M_CMC})")
    print(f"{'p':>4} | " + " | ".join(f"{'edge ' + names[g]:>9}" for g in range(4)))
    print("-" * 50)
    for p in P_VALUES:
        gains = cmc_gain(chosen, p, M_CMC, rng)
        print(f"{p:>4} | " + " | ".join(f"{gn:>9.5f}" for gn in gains))


if __name__ == "__main__":
    main()
