# Network Reliability – Project, Part C: BIM-Spectrum

Authors: Kobi Loya, Roman Vikhman

Finds the most important edges of the dodecahedron network (20 reliable nodes,
30 unreliable edges, Terminal Connectivity with terminals 4, 10, 17) using the
Cumulative BIM-spectrum.

## Run

```
python bim_spectrum_reliability.py > results/run_output.txt   # sections (1)-(5), Tables 1-4 (~1.5 s)
python draw_network.py                                        # section (6) -> results/network_groups.png (matplotlib)
```

`bim_spectrum_reliability.py` uses the Python standard library only; seed = 2026.

## Files

- `bim_spectrum_reliability.py` – cumulative D-spectrum, cumulative C*-spectrum and BIM-spectrum, grouping, BIM / gain, CMC gain
- `draw_network.py` – network drawing with the importance groups
- `results/` – `run_output.txt`, `network_groups.png`, `verify_output.txt`
- `report/` – the report (PDF / DOCX) and the scripts that build it
- `validation/verify_part_c.py` – optional checks (lecture example, exact values); needs the `part-a-cmc` folder next to this one
