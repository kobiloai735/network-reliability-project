"""
Network Reliability – Project Part C, section (6)
Draws the dodecahedron network, marks the terminals and colours each edge by
its importance group (the groups printed by bim_spectrum_reliability.py,
read from results/run_output.txt).

Usage:  python bim_spectrum_reliability.py > results/run_output.txt
        python draw_network.py            -> results/network_groups.png

Authors: Kobi Loya, Roman Vikhman
"""
import math
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                       # noqa: E402

from bim_spectrum_reliability import EDGES, TERMINALS  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def node_positions():
    """Planar layout of Figure 4.2: outer pentagon 1-5, middle ring 6-15,
    inner pentagon 16-20.  Outer k is above middle 2k+6, inner s above middle 2s-27."""
    pos, base = {}, 90.0
    for k in range(1, 6):                              # 1..5
        a = math.radians(base - 72 * (k - 1))
        pos[k] = (3.0 * math.cos(a), 3.0 * math.sin(a))
    for m in range(6, 16):                             # 6..15, node 8 under node 1
        a = math.radians(base - 36 * (m - 8))
        pos[m] = (2.0 * math.cos(a), 2.0 * math.sin(a))
    for s in range(16, 21):                            # 16..20, node 17 inside node 7
        a = math.radians(base - 36 * (2 * s - 35))
        pos[s] = (1.0 * math.cos(a), 1.0 * math.sin(a))
    return pos


def read_groups():
    txt = open(os.path.join(HERE, "results", "run_output.txt"), encoding="utf-8").read()
    lines = re.findall(r"^Group \d+.*$", txt, re.M)
    return [[int(x) for x in re.findall(r"e(\d+)\(", line)] for line in lines]


def main():
    groups = read_groups()
    pos = node_positions()
    style = [  # group 1 = most important
        ("#c0392b", 5.0, "Group 1 – most important"),
        ("#e67e22", 3.2, "Group 2 – medium"),
        ("#95a5a6", 1.6, "Group 3 – least important"),
    ]
    group_of = {e: g for g, members in enumerate(groups) for e in members}

    fig, ax = plt.subplots(figsize=(8.5, 8.5))
    for idx, (u, v) in enumerate(EDGES, 1):
        color, width, _ = style[min(group_of[idx], len(style) - 1)]
        (x1, y1), (x2, y2) = pos[u], pos[v]
        ax.plot([x1, x2], [y1, y2], color=color, lw=width, solid_capstyle="round", zorder=1)
        mx, my = (x1 + x2) / 2, (y1 + y2) / 2
        ax.text(mx, my, f"e{idx}", fontsize=8, ha="center", va="center", zorder=3,
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.85))
    for node, (x, y) in pos.items():
        term = node in TERMINALS
        ax.scatter([x], [y], s=520 if term else 300, zorder=2,
                   c="#1f3b63" if term else "white", edgecolors="#1f3b63", linewidths=2)
        ax.text(x, y, str(node), ha="center", va="center", zorder=4, fontsize=10,
                color="white" if term else "#1f3b63", fontweight="bold")
    for color, width, label in style[:len(groups)]:
        ax.plot([], [], color=color, lw=width, label=label)
    ax.scatter([], [], s=200, c="#1f3b63", label="Terminal (4, 10, 17)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.08), ncol=2, frameon=False, fontsize=10)
    ax.set_title("Dodecahedron network – edge importance groups (Cumulative BIM-spectrum, M=10000)",
                 fontsize=11)
    ax.set_aspect("equal")
    ax.axis("off")
    out = os.path.join(HERE, "results", "network_groups.png")
    fig.savefig(out, dpi=160, bbox_inches="tight")
    print("saved", out)


if __name__ == "__main__":
    main()
