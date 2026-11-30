import csv
import sys
from collections import OrderedDict

rows = list(csv.DictReader(open(sys.argv[1])))
fid_path = sys.argv[2] if len(sys.argv) > 2 else None
for r in rows:
    r["n"], r["t"], r["ms"] = int(r["num_qubits"]), int(r["num_threads"]), float(r["mean_time_ms"])
    r["opt"], r["fus"] = r["optimized"] == "true", r["fusion"] == "true"

sv = [r for r in rows if r["representation"] == "statevector"]
dm = [r for r in rows if r["representation"] == "density_matrix"]

from collections import Counter
max_t = Counter(r["t"] for r in sv).most_common(1)[0][0] if sv else 1

def pick(cands, **want):
    hit = [r for r in cands if all(r[k] == v for k, v in want.items())]
    return hit[-1] if hit else None

def ms(r, nd=3):
    return "-" if r is None else f"{r['ms']:.{nd}f}"

out = ["# QuRASP: the paper's tables", ""]
machine_t = max_t

if fid_path:
    try:
        f = list(csv.DictReader(open(fid_path)))
        worst = lambda mode: min((float(x["fidelity"]) for x in f if x["mode"] == mode), default=None)
        qft = lambda n: next((float(x["fidelity"]) for x in f if x["mode"] == "density_matrix_noisy"
                              and x["workload"] == "qft" and int(x["qubits"]) == n), None)
        ref = f[0]["reference"] if f else "-"
        out += [f"## Table 3: numerical agreement (vs {ref})", "", "| Simulation | Configuration | Fidelity |", "|---|---|---|"]
        for label, conf, v in [("Noiseless", "State vector", worst("statevector")),
                               ("Noiseless", "Density matrix", worst("density_matrix")),
                               ("Noisy density matrix", "Minimum observed", worst("density_matrix_noisy")),
                               ("Noisy density matrix", f"QFT, 2 qubits vs. {ref}", qft(2)),
                               ("Noisy density matrix", f"QFT, 4 qubits vs. {ref}", qft(4))]:
            out.append(f"| {label} | {conf} | {'-' if v is None else f'{v:.10f}'} |")
        out.append("")
    except FileNotFoundError:
        pass

full = dict(representation="statevector", opt=True, fus=True, t=max_t)
sizes = sorted({r["n"] for r in sv if r["benchmark"] == "qft" and r["t"] == max_t})
big = max(sizes) if sizes else 28

names = OrderedDict([("qft", "QFT"), ("rqc", "RQC"), ("hea", "HEA"), ("ghz", "GHZ"),
                     ("micro1q", "Single-qubit operations"), ("micro2q", "CX operations")])
out += [f"## Table 4: state-vector execution times at {big} qubits", "", "| Workload | Execution time (ms) |", "|---|---|"]
for k, label in names.items():
    r = pick(sv, benchmark=k, n=big, t=max_t, opt=True) if k not in ("qft",) else pick(sv, benchmark=k, n=big, **full)
    out.append(f"| {label} | {ms(r)} |")
q, g = pick(sv, benchmark="qft", n=big, **full), pick(sv, benchmark="ghz", n=big, t=max_t)
if q and g:
    out.append(f"\nQFT / GHZ at {big} qubits: {q['ms'] / g['ms']:.1f}x")
out.append("")

dmn = [r for r in dm if r["noise_model"] == "none"]
dbig = max((r["n"] for r in dmn), default=12)
out += [f"## Table 5: noiseless density-matrix execution times at {dbig} qubits", "", "| Workload | Execution time (ms) |", "|---|---|"]
for k, label in names.items():
    out.append(f"| {label} | {ms(pick(dmn, benchmark=k, n=dbig))} |")
out.append("")

noisy = pick(dm, benchmark="qft", n=dbig, noise_model="depolarizing")
clean = pick(dmn, benchmark="qft", n=dbig)
out += ["## Table 6: QFT, QuRASP column", "", "| Configuration | QuRASP (ms) |", "|---|---|",
        f"| {big}-qubit state vector, noiseless | {ms(q)} |",
        f"| {dbig}-qubit density matrix, noiseless | {ms(clean)} |",
        f"| {dbig}-qubit density matrix, noisy | {ms(noisy)} |"]
if noisy and clean:
    out.append(f"\nNoisy / noiseless at {dbig} qubits: {noisy['ms'] / clean['ms']:.2f}x")
out.append("")

out += ["## Table 7: effect of optimization on state-vector QFT", "",
        "| Qubits | No optimization (ms) | Optimizer only (ms) | Optimizer + fusion (ms) | Reduction, optimizer (%) | Reduction, total (%) | Passes (none / opt / fused) |",
        "|---|---|---|---|---|---|---|"]
best_total = None
for n in sizes:
    a = pick(sv, benchmark="qft", n=n, t=max_t, opt=False, fus=False)
    b = pick(sv, benchmark="qft", n=n, t=max_t, opt=True, fus=False)
    c = pick(sv, benchmark="qft", n=n, **full) or (pick(sv, benchmark="qft", n=n, t=max_t, opt=True) if n < 14 else None)
    red = lambda x, y: "-" if not (x and y) else f"{(1 - y['ms'] / x['ms']) * 100:.2f}"
    if a and c:
        v = (1 - c["ms"] / a["ms"]) * 100
        best_total = v if best_total is None else max(best_total, v)
    passes = " / ".join("-" if r is None else r["passes"] for r in (a, b, c))
    out.append(f"| {n} | {ms(a)} | {ms(b)} | {ms(c)} | {red(a, b)} | {red(a, c)} | {passes} |")
if best_total is not None:
    out.append(f"\nLargest total reduction: {best_total:.2f}% (fusion is used from 14 qubits)")
out.append("")

qf = [r for r in sv if r["benchmark"] == "qft" and r["opt"] and (r["fus"] or r["n"] < 14)]
multi = [n for n in {r["n"] for r in qf} if len({r["t"] for r in qf if r["n"] == n}) > 1]
tn = 20 if 20 in multi else (multi[0] if multi else None)
thr = sorted([r for r in qf if r["n"] == tn], key=lambda r: r["t"])
thr = list(OrderedDict((r["t"], r) for r in thr).values())
if thr:
    base = next((r for r in thr if r["t"] == 1), thr[0])
    out += [f"## Table 8: strong scaling, {tn}-qubit QFT", "", "| Threads | Execution time (ms) | Speedup |", "|---|---|---|"]
    for r in thr:
        out.append(f"| {r['t']} | {r['ms']:.3f} | {base['ms'] / r['ms']:.2f}x |")
    out.append("")

sec = lambda r: "-" if r is None else f"{r['ms'] / 1e3:.6g}"
out += ["## Figure data (seconds)", "", "| Qubits | QFT (Fig. 2) | HEA (Fig. 3) |", "|---|---|---|"]
for n in sizes:
    a, b = pick(sv, benchmark="qft", n=n, **full) or pick(sv, benchmark="qft", n=n, t=max_t, opt=True), pick(sv, benchmark="hea", n=n, t=max_t, opt=True)
    out.append(f"| {n} | {sec(a)} | {sec(b)} |")
out += ["", "| Qubits | DM noiseless (Fig. 4) | DM noisy (Fig. 5) |", "|---|---|---|"]
for n in sorted({r["n"] for r in dm if r["benchmark"] == "qft"}):
    a, b = pick(dmn, benchmark="qft", n=n), pick(dm, benchmark="qft", n=n, noise_model="depolarizing")
    out.append(f"| {n} | {sec(a)} | {sec(b)} |")
print("\n".join(out))
