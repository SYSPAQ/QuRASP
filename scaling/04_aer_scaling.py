import argparse
import csv
import os
import time

from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator

ap = argparse.ArgumentParser()
ap.add_argument("--qasm", default=os.path.expanduser("~/QuRASP/paper_qasm"))
ap.add_argument("--out", default="results")
ap.add_argument("--reps", type=int, default=3)
args = ap.parse_args()

os.makedirs(args.out, exist_ok=True)
np_ = os.cpu_count()
threads = sorted({t for t in (1, 2, 4, 6, 8, 12, 16, 20, 24, 32, np_) if t <= np_})
path = os.path.join(args.out, "aer_scaling.csv")
with open(path, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["circuit", "num_qubits", "num_threads", "min_time_ms", "min_wall_ms"])
    for c in ("qft", "hea"):
        for n in (24, 26, 28):
            qc = QuantumCircuit.from_qasm_file(os.path.join(args.qasm, f"{c}_{n}.qasm"))
            qc.remove_final_measurements()
            qc.measure_all()
            for t in threads:
                sim = AerSimulator(method="statevector", max_parallel_threads=t,
                                   max_parallel_experiments=1, max_parallel_shots=1)
                tqc = transpile(qc, sim, optimization_level=0)
                sim.run(tqc, shots=1).result()
                inner, wall = [], []
                for _ in range(args.reps):
                    t0 = time.perf_counter()
                    res = sim.run(tqc, shots=1).result()
                    wall.append((time.perf_counter() - t0) * 1e3)
                    inner.append(res.results[0].time_taken * 1e3)
                row = [c, n, t, f"{min(inner):.3f}", f"{min(wall):.3f}"]
                w.writerow(row)
                f.flush()
                print(*row, sep=",", flush=True)
print("done:", path)
