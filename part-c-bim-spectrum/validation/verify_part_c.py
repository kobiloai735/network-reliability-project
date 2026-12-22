"""
Validation checks for Part C (not part of the submitted program).

1. The simulation code reproduces the lecture's BIM-spectrum example
   (triangle + edge, S-T connectivity): Y_i and Z_ij from all 4! permutations.
2. Exact values for the dodecahedron (frontier DP from Part A, run on G, G/e):
      y_i  = N_i / C(n,i)                  N_i   = # UP edge sets of size i
      z_ij = N_(i-1)(G/e_j) / C(n,i)       sets of size i that contain e_j
      F_i  = 1 - y_(n-i)                   (cumulative D-spectrum)
      BIM_j(p) = R(G/e_j) - R(G-e_j),  Gain_j(p) = R(G/e_j) - R(G)
   and the lecture's BIM formula evaluated on the exact y, z.
3. Comparison of the submitted run (results/run_output.txt) with the exact values.

Needs ../part-a-cmc/validation/exact_validation.py (exact_counts).
"""
import itertools
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
sys.path.insert(0, os.path.join(HERE, "..", "..", "part-a-cmc", "validation"))
import bim_spectrum_reliability as prog          # noqa: E402
from exact_validation import exact_counts        # noqa: E402

E, T, n = prog.EDGES, prog.TERMINALS, prog.N_EDGES


# ---------------------------------------------------------------- 1. lecture example
def lecture_example():
    # nodes: S=1, x=2, a=3, T=4; edges 1:S-x, 2:x-a, 3:S-a, 4:a-T
    edges = [(1, 2), (2, 3), (1, 3), (3, 4)]
    m = len(edges)
    Y = [0] * (m + 1)
    Z = [[0] * m for _ in range(m + 1)]
    for perm in itertools.permutations(range(m)):
        r = prog.construction_anchor(list(perm), edges, 4, (1, 4))
        for i in range(r, m + 1):
            Y[i] += 1
            for e in perm[:i]:
                Z[i][e] += 1
    print("1. Lecture example (triangle + edge), counts over 4! = 24 permutations")
    print("   i | Y_i | Z_i1 Z_i2 Z_i3 Z_i4")
    for i in range(1, m + 1):
        print(f"   {i} | {Y[i]:>3} | " + " ".join(f"{c:>4}" for c in Z[i]))
    expected = {1: [0, 0, 0, 0], 2: [0, 0, 4, 4], 3: [12, 12, 12, 18], 4: [24, 24, 24, 24]}
    ok = all(Z[i] == expected[i] for i in expected)
    print("   matches the lecture slide (BIM spectrum table):", ok)
    return ok


# ---------------------------------------------------------------- 2. exact values
def contract(j):
    u, v = E[j]
    ed = [(u if a == v else a, u if b == v else b) for k, (a, b) in enumerate(E) if k != j]
    return ed, tuple(u if t == v else t for t in T)


def poly_rel(counts, p, m):
    return sum(c * p ** k * (1 - p) ** (m - k) for k, c in enumerate(counts))


NG = exact_counts(E, T)
y_ex = [NG[i] / math.comb(n, i) for i in range(1, n + 1)]
F_ex = [1 - (y_ex[n - i - 1] if n - i >= 1 else 0.0) for i in range(1, n + 1)]
z_ex = [[0.0] * n for _ in range(n)]
NC, ND = {}, {}
for j in range(n):
    NC[j] = exact_counts(*contract(j))
    ND[j] = exact_counts([e for k, e in enumerate(E) if k != j], T)
    for i in range(1, n + 1):
        z_ex[i - 1][j] = NC[j][i - 1] / math.comb(n, i)


def R_ex(p):
    return poly_rel(NG, p, n)


def bim_ex(j, p):
    return poly_rel(NC[j], p, n - 1) - poly_rel(ND[j], p, n - 1)


def gain_ex(j, p):
    return poly_rel(NC[j], p, n - 1) - R_ex(p)


# ---------------------------------------------------------------- 3. compare with the run
def read_run():
    txt = open(os.path.join(HERE, "..", "results", "run_output.txt"), encoding="utf-8").read()
    t1 = {int(a): (float(b), float(c)) for a, b, c in
          re.findall(r"^\s*(\d+) \|\s*([\d.]+) \|\s*([\d.]+)\s*$", txt.split("Table 1")[1].split("\n\n")[0], re.M)}
    chosen = [int(x) - 1 for x in re.findall(r"[abcd] = e(\d+)", txt)]
    groups = [[int(x) for x in re.findall(r"e(\d+)\(", line)]
              for line in re.findall(r"^Group \d+.*$", txt, re.M)]
    t3 = {}
    for line in txt.split("Table 3")[1].split("\n\n")[0].splitlines():
        nums = re.findall(r"-?\d+\.\d+", line)
        if len(nums) == 10:
            t3[float(nums[0])] = [float(x) for x in nums[1:9]]
    t4 = {}
    for line in txt.split("Table 4")[1].splitlines():
        nums = re.findall(r"-?\d+\.\d+", line)
        if len(nums) == 5:
            t4[float(nums[0])] = [float(x) for x in nums[1:]]
    return t1, chosen, groups, t3, t4


def main():
    ok1 = lecture_example()

    # the lecture's BIM formula on exact y, z must give the exact BIM
    worst = max(abs(prog.bim(y_ex, z_ex, j, p) - bim_ex(j, p))
                for j in range(n) for p in prog.P_VALUES)
    worst_g = max(abs(prog.reliability_edge_up(z_ex, j, p) - prog.reliability(y_ex, p) - gain_ex(j, p))
                  for j in range(n) for p in prog.P_VALUES)
    print(f"\n2. Lecture BIM formula on exact (y, z) vs exact BIM: max |diff| = {worst:.2e}")
    print(f"   R(p_j=1) - R(p) from exact (y, z) vs exact gain: max |diff| = {worst_g:.2e}")

    t1, chosen, groups, t3, t4 = read_run()
    print("\n3a. Table 1 vs exact F_i (largest deviation, in standard errors)")
    for col, M in ((0, 1000), (1, 10000)):
        dev = max((abs(t1[i][col] - F_ex[i - 1]) / math.sqrt(max(F_ex[i - 1] * (1 - F_ex[i - 1]), 1e-12) / M), i)
                  for i in range(1, n + 1) if 0 < F_ex[i - 1] < 1)
        print(f"    M={M}: max {dev[0]:.2f} SE at i={dev[1]}")

    print("\n3b. Exact importance: S_j = sum_i z_ij, and BIM at p = 0.5 / 0.9 (sorted by S)")
    S_ex = [sum(z_ex[i][j] for i in range(n)) for j in range(n)]
    for j in sorted(range(n), key=lambda k: -S_ex[k]):
        print(f"    e{j + 1:<2} {str(E[j]):<9} S={S_ex[j]:.4f}  BIM(0.5)={bim_ex(j, 0.5):.4f}"
              f"  BIM(0.9)={bim_ex(j, 0.9):.4f}")
    print("    run groups:", groups)

    names = "abcd"
    print("\n3c. Table 3 (spectrum, M=10000) vs exact   [BIM_run / BIM_exact | Gain_run / Gain_exact]")
    for p in prog.P_VALUES:
        cells = []
        for g, j in enumerate(chosen):
            cells.append(f"{names[g]}: {t3[p][2 * g]:.4f}/{bim_ex(j, p):.4f} | "
                         f"{t3[p][2 * g + 1]:.4f}/{gain_ex(j, p):.4f}")
        print(f"    p={p}: " + "   ".join(cells))

    print("\n3d. Table 4 (CMC, M=10000) vs exact gain   [run / exact (z = deviation in SE)]")
    for p in prog.P_VALUES:
        cells = []
        for g, j in enumerate(chosen):
            ge = gain_ex(j, p)
            se = math.sqrt(ge * (1 - ge) / prog.M_CMC)
            cells.append(f"{names[g]}: {t4[p][g]:.5f}/{ge:.5f} (z={(t4[p][g] - ge) / se:+.1f})")
        print(f"    p={p}: " + "  ".join(cells))
    print("\nlecture example OK:", ok1)


if __name__ == "__main__":
    main()
