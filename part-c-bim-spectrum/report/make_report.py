"""Builds report.md for Part C. All result tables are read from ../results/run_output.txt
and ../results/verify_output.txt (no manual copying)."""
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
txt = open(os.path.join(RES, "run_output.txt"), encoding="utf-8").read()
ver = open(os.path.join(RES, "verify_output.txt"), encoding="utf-8").read()


def block(name, src=txt):
    return src.split(name)[1].split("\n\n")[0].splitlines()


def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + ":---:|" * len(header)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


# Table 1
t1 = [m.groups() for m in (re.match(r"\s*(\d+) \|\s*([\d.]+) \|\s*([\d.]+)\s*$", l)
                           for l in block("Table 1")) if m]
assert len(t1) == 30
T1 = md_table(["i", "M=1000 (F_i)", "M=10000 (F_i)"], t1)

# groups and chosen edges
groups = re.findall(r"^Group (\d+) \((\d+) edges\): (.*)$", txt, re.M)
assert len(groups) == 3
labels = {"1": "הכי חשובות", "2": "חשיבות בינונית", "3": "הכי פחות חשובות"}
glines = []
for g, cnt, body in groups:
    edges = re.findall(r"e(\d+)(\(\d+, \d+\)) S=([\d.]+)", body)
    glines.append(f"- **קבוצה {g} – {labels[g]} ({cnt} צלעות):** "
                  + ", ".join(f"e{e} {uv.replace(' ', '')}" for e, uv, _ in edges))
    glines.append(f"    - טווח $S_j$: {edges[-1][2]} – {edges[0][2]}")
GROUPS = "\n".join(glines)
chosen = re.findall(r"([abcd]) = e(\d+)(\(\d+, \d+\))", txt)
assert len(chosen) == 4
name = {k: f"e{e} {uv.replace(' ', '')}" for k, e, uv in chosen}
CHOSEN = ", ".join(f"{k} = {name[k]}" for k in "abcd")

# Table 2
t2 = []
for l in block("Table 2"):
    nums = re.findall(r"\d+\.\d+", l)
    m = re.match(r"\s*(\d+) \|", l)
    if m and len(nums) == 8:
        t2.append([m.group(1)] + nums)
assert len(t2) == 30
hdr2 = ["i"] + [f"{k} ({name[k].split()[0]}) M={M}" for k in "abcd" for M in (1000, 10000)]
T2 = md_table(hdr2, t2)

# Table 3
t3 = []
for l in block("Table 3"):
    nums = re.findall(r"-?\d+\.\d+", l)
    if len(nums) == 10:
        t3.append(nums[:9])
assert len(t3) == 6
hdr3 = ["p"] + [f"{h} {k}" for k in "abcd" for h in ("BIM", "Gain")]
T3 = md_table(hdr3, t3)

# Table 4
t4 = []
for l in txt.split("Table 4")[1].splitlines():
    nums = re.findall(r"-?\d+\.\d+", l)
    if len(nums) == 5:
        t4.append(nums)
assert len(t4) == 6
T4 = md_table(["p"] + [f"edge {k} ({name[k].split()[0]})" for k in "abcd"], t4)

# validation table: Gain spectrum / CMC / exact, from verify_output.txt
spec = {}
for l in ver.split("3c.")[1].split("3d.")[0].splitlines():
    m = re.match(r"\s*p=([\d.]+): (.*)", l)
    if m:
        cells = re.findall(r"([abcd]): [-\d.]+/[-\d.]+ \| (-?[\d.]+)/(-?[\d.]+)", m.group(2))
        spec[m.group(1)] = {k: (g, ge) for k, g, ge in cells}
cmc = {}
for l in ver.split("3d.")[1].splitlines():
    m = re.match(r"\s*p=([\d.]+): (.*)", l)
    if m:
        cells = re.findall(r"([abcd]): (-?[\d.]+)/(-?[\d.]+)", m.group(2))
        cmc[m.group(1)] = {k: (g, ge) for k, g, ge in cells}
tv = []
for p in spec:
    row = [p]
    for k in "abcd":
        row.append(f"{float(spec[p][k][0]):.4f} / {float(cmc[p][k][0]):.4f} / **{float(cmc[p][k][1]):.4f}**")
    tv.append(row)
TV = md_table(["p"] + [f"{k} ({name[k].split()[0]})" for k in "abcd"], tv)

tpl = open(os.path.join(HERE, "report_template.md"), encoding="utf-8").read()
out = (tpl.replace("{{T1}}", T1).replace("{{T2}}", T2).replace("{{T3}}", T3).replace("{{T4}}", T4)
          .replace("{{TV}}", TV).replace("{{GROUPS}}", GROUPS).replace("{{CHOSEN}}", CHOSEN)
          .replace("{{A_NAME}}", name["a"]).replace("{{B_NAME}}", name["b"])
          .replace("{{C_NAME}}", name["c"]).replace("{{D_NAME}}", name["d"]))
assert "{{" not in out
open(os.path.join(HERE, "report.md"), "w", encoding="utf-8").write(out)
print("report.md written")
