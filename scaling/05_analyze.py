import csv
import os
import sys
from collections import defaultdict

RES = sys.argv[1] if len(sys.argv) > 1 else "results"
FIG = os.path.join(RES, "figdata")
os.makedirs(FIG, exist_ok=True)


def read(name):
    p = os.path.join(RES, name)
    return list(csv.DictReader(open(p))) if os.path.exists(p) else []


times = defaultdict(dict)
passes = {}
for r in read("qurasp_scaling.csv"):
    if r["representation"] != "statevector":
        continue
    fused = r["fusion"] == "true"
    key = ("QuRASP" if fused else "QuRASP-nofusion", r["benchmark"], int(r["num_qubits"]))
    t = int(r["num_threads"])
    times[key][t] = float(r["min_time_ms"])
    passes[key] = int(r["passes"])
for r in read("quest_scaling.csv"):
    times[("QuEST", r["circuit"], int(r["num_qubits"]))][int(r["num_threads"])] = float(r["min_time_ms"])
for r in read("aer_scaling.csv"):
    times[("Aer", r["circuit"], int(r["num_qubits"]))][int(r["num_threads"])] = float(r["min_time_ms"])

stream = {int(r["threads"]): r for r in read("stream.csv")}
peak = max((float(r["triad_gbs"]) for r in stream.values()), default=None)

lines = ["# Strong scaling (min time over repeats)", "",
         "| simulator | circuit | qubits | T(1) ms | best T ms | at threads | speedup | efficiency |",
         "|---|---|---|---|---|---|---|---|"]
for key in sorted(times):
    tt = times[key]
    if 1 not in tt or len(tt) < 2:
        continue
    tbest = min(tt, key=tt.get)
    sp = tt[1] / tt[tbest]
    lines.append(f"| {key[0]} | {key[1]} | {key[2]} | {tt[1]:.1f} | {tt[tbest]:.1f} | {tbest} | {sp:.2f} | {sp / tbest:.2f} |")

groups = defaultdict(list)
for key in times:
    groups[(key[1], key[2])].append(key[0])
order = ["QuRASP", "QuRASP-nofusion", "QuEST", "Aer"]
for (c, n), sims in sorted(groups.items()):
    sims = [s for s in order if s in sims]
    ts = sorted({t for s in sims for t in times[(s, c, n)]})
    if len(ts) < 3:
        continue
    with open(os.path.join(FIG, f"scaling_{c}_{n}.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["threads"] + [f"{s}_ms" for s in sims] + [f"{s}_speedup" for s in sims] + [f"{s}_eff" for s in sims])
        for t in ts:
            row = [t]
            vals = [times[(s, c, n)].get(t) for s in sims]
            row += [f"{v:.3f}" if v else "" for v in vals]
            sp = [(times[(s, c, n)][1] / v) if v and 1 in times[(s, c, n)] else None for s, v in zip(sims, vals)]
            row += [f"{x:.3f}" if x else "" for x in sp]
            row += [f"{x / t:.3f}" if x else "" for x in sp]
            w.writerow(row)

bw_rows = []
for key, tt in times.items():
    if key[0].startswith("QuRASP") and key in passes:
        n = key[2]
        nbytes = passes[key] * 2 * 16 * (1 << n)
        for t, ms in tt.items():
            bw_rows.append((key[0], key[1], n, t, passes[key], nbytes / (ms * 1e-3) / 1e9))
if bw_rows:
    with open(os.path.join(FIG, "bandwidth.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["variant", "circuit", "num_qubits", "threads", "passes", "nominal_gbs", "stream_copy_gbs", "stream_triad_gbs", "fraction_of_peak_triad"])
        for v, c, n, t, p, gbs in sorted(bw_rows):
            s = stream.get(t, {})
            w.writerow([v, c, n, t, p, f"{gbs:.2f}", s.get("copy_gbs", ""), s.get("triad_gbs", ""), f"{gbs / peak:.2f}" if peak else ""])
    lines += ["", "# Nominal memory traffic of QuRASP (passes x 32 B x 2^n per second)", "",
              "| variant | circuit | qubits | threads | GB/s | STREAM triad GB/s |", "|---|---|---|---|---|---|"]
    for v, c, n, t, p, gbs in sorted(bw_rows):
        if n >= 24:
            s = stream.get(t, {})
            lines.append(f"| {v} | {c} | {n} | {t} | {gbs:.1f} | {s.get('triad_gbs', '-')} |")

open(os.path.join(RES, "summary.md"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
print(f"\nfigure data: {FIG}/")
