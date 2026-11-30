import argparse
import csv
import os
import platform
import statistics
import time

import qiskit
import qiskit_aer
from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, depolarizing_error

def noise_model(p):
    nm = NoiseModel()
    nm.add_all_qubit_quantum_error(depolarizing_error(4 * p / 3, 1), ["h", "x", "y", "z", "s", "t", "rx", "ry", "rz"])
    nm.add_all_qubit_quantum_error(depolarizing_error(16 * (2 * p) / 15, 2), ["cx", "cz", "swap"])
    return nm

def time_aer(qc, sim, reps, warmup):
    qc = qc.copy()
    qc.remove_final_measurements()
    qc.measure_all()
    tqc = transpile(qc, sim, optimization_level=0)
    for _ in range(warmup):
        sim.run(tqc, shots=1).result()
    wall, inner = [], []
    for _ in range(reps):
        t = time.perf_counter()
        res = sim.run(tqc, shots=1).result()
        wall.append((time.perf_counter() - t) * 1e3)
        inner.append(res.results[0].time_taken * 1e3)
    sd = statistics.stdev(wall) if len(wall) > 1 else 0.0
    return statistics.mean(wall), sd, statistics.mean(inner), len(tqc.data)

def library_qft(n):
    try:
        from qiskit.circuit.library import QFT
        return QFT(n, do_swaps=True).decompose()
    except Exception:
        from qiskit.circuit.library import QFTGate
        qc = QuantumCircuit(n)
        qc.append(QFTGate(n), range(n))
        return transpile(qc, basis_gates=["h", "cp", "swap"], optimization_level=0)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("qasm_dir")
    ap.add_argument("--qurasp-csv", help="paper_benchmarks.csv from run_paper_benchmarks_full.sh")
    ap.add_argument("--out", default="aer_paper")
    ap.add_argument("--reps", type=int, default=5)
    ap.add_argument("--warmup", type=int, default=1)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--noise-rate", type=float, default=0.001)
    args = ap.parse_args()

    big, dmbig = (16, 6) if args.quick else (28, 12)
    sv_sizes = list(range(10, big + 1, 2))
    dm_sizes = list(range(2, dmbig + 1, 2))
    load = lambda name, n: QuantumCircuit.from_qasm_file(os.path.join(args.qasm_dir, f"{name}_{n}.qasm"))

    sv = AerSimulator(method="statevector")
    dm = AerSimulator(method="density_matrix")
    dmn = AerSimulator(method="density_matrix", noise_model=noise_model(args.noise_rate))
    plan = []
    for c in ("qft", "hea"):
        plan += [("statevector", c, n, sv) for n in sv_sizes]
    plan += [("statevector", c, big, sv) for c in ("rqc", "ghz", "micro1q", "micro2q")]
    plan += [("statevector_library_qft", "qft", n, sv) for n in sv_sizes]
    plan += [("density_matrix", "qft", n, dm) for n in dm_sizes]
    plan += [("density_matrix_noisy", "qft", n, dmn) for n in dm_sizes]
    plan += [("density_matrix", c, dmbig, dm) for c in ("rqc", "hea", "ghz", "micro1q", "micro2q")]

    print(f"Qiskit {qiskit.__version__}, Aer {qiskit_aer.__version__}, {os.cpu_count()} threads, "
          f"{args.warmup} warm-up + mean of {args.reps}", flush=True)
    rows = []
    for exp, c, n, sim in plan:
        qc = library_qft(n) if exp == "statevector_library_qft" else load(c, n)
        mean, sd, inner, gates = time_aer(qc, sim, args.reps, args.warmup)
        rows.append({"experiment": exp, "circuit": c, "qubits": n, "gates": gates,
                     "aer_mean_ms": mean, "aer_std_ms": sd, "aer_time_taken_ms": inner})
        print(f"  {exp:<24} {c:<8} {n:>3} q  {gates:>5} gates  {mean:12.3f} ms  (Aer internal {inner:.3f} ms)", flush=True)

    with open(args.out + ".csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    q = {}
    if args.qurasp_csv:
        from collections import Counter
        qr = list(csv.DictReader(open(args.qurasp_csv)))
        tmain = Counter(r["num_threads"] for r in qr if r["representation"] == "statevector").most_common(1)[0][0]
        for r in qr:
            n = int(r["num_qubits"])
            if r["representation"] == "statevector":
                if r["num_threads"] != tmain or r["optimized"] != "true" or (n >= 14 and r["fusion"] != "true"):
                    continue
                key = ("statevector", r["benchmark"], n)
            else:
                key = ("density_matrix_noisy" if r["noise_model"] == "depolarizing" else "density_matrix", r["benchmark"], n)
            q[key] = float(r["mean_time_ms"])

    def line(exp, c, n, label):
        a = next((r for r in rows if r["experiment"] == exp and r["circuit"] == c and r["qubits"] == n), None)
        b = q.get((exp if exp != "statevector_library_qft" else "statevector", c, n))
        ratio = "-" if not (a and b) else (f"QuRASP {a['aer_mean_ms'] / b:.2f}x faster" if b <= a["aer_mean_ms"]
                                           else f"QuRASP {b / a['aer_mean_ms']:.2f}x slower")
        fa = "-" if not a else f"{a['aer_mean_ms']:.3f}"
        fb = "-" if b is None else f"{b:.3f}"
        return f"| {label} | {fb} | {fa} | {ratio} |"

    md = ["# Qiskit Aer on the paper's circuits", "",
          f"- {platform.processor() or platform.machine()} ({platform.system()} {platform.release()}), {os.cpu_count()} threads; "
          f"Qiskit {qiskit.__version__}, Aer {qiskit_aer.__version__}",
          f"- Mean of {args.reps} after {args.warmup} warm-up; identical circuits (QASM exported from QuRASP); "
          "Aer default settings (all cores, fusion on).", ""]
    md += ["## Table 6 (identical circuits)", "", "| Configuration | QuRASP (ms) | Aer (ms) | Result |", "|---|---|---|---|",
           line("statevector", "qft", big, f"{big}-qubit state vector, noiseless"),
           line("density_matrix", "qft", dmbig, f"{dmbig}-qubit density matrix, noiseless"),
           line("density_matrix_noisy", "qft", dmbig, f"{dmbig}-qubit density matrix, noisy"), ""]
    md += [f"## Table 4 workloads at {big} qubits (statevector)", "", "| Workload | QuRASP (ms) | Aer (ms) | Result |", "|---|---|---|---|"]
    md += [line("statevector", c, big, c) for c in ("qft", "rqc", "hea", "ghz", "micro1q", "micro2q")] + [""]
    md += [f"## Table 5 workloads at {dmbig} qubits (density matrix)", "", "| Workload | QuRASP (ms) | Aer (ms) | Result |", "|---|---|---|---|"]
    md += [line("density_matrix", c, dmbig, c) for c in ("qft", "rqc", "hea", "ghz", "micro1q", "micro2q")] + [""]
    for exp, c, title in [("statevector", "qft", "Fig. 2: statevector QFT"), ("statevector", "hea", "Fig. 3: statevector HEA"),
                          ("density_matrix", "qft", "Fig. 4: density-matrix QFT"), ("density_matrix_noisy", "qft", "Fig. 5: noisy density-matrix QFT")]:
        sizes = dm_sizes if exp.startswith("density") else sv_sizes
        md += [f"## {title}", "", "| Qubits | QuRASP (ms) | Aer (ms) | Result |", "|---|---|---|---|"]
        md += [line(exp, c, n, str(n)) for n in sizes] + [""]
    md += ["## Reference: Aer on Qiskit's library QFT (native controlled-phase gates)", "",
           "Same QFT unitary built from H, CP and SWAP (fewer gates). QuRASP column: its own (decomposed) QFT.", "",
           "| Qubits | QuRASP (ms) | Aer, library QFT (ms) | Result |", "|---|---|---|---|"]
    md += [line("statevector_library_qft", "qft", n, str(n)) for n in sv_sizes]
    with open(args.out + ".md", "w") as f:
        f.write("\n".join(md) + "\n")
    print(f"\nwrote {args.out}.csv and {args.out}.md")

if __name__ == "__main__":
    main()
