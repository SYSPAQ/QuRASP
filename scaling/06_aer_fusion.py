import argparse
import csv
import os
import time

from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator

ap = argparse.ArgumentParser()
ap.add_argument("--qasm", default=os.path.expanduser("~/QuRASP/paper_qasm"))
ap.add_argument("--out", default="results")
ap.add_argument("--qubits", type=int, default=24)
ap.add_argument("--reps", type=int, default=3)
args = ap.parse_args()

os.makedirs(args.out, exist_ok=True)
np_ = os.cpu_count()
threads = sorted({t for t in (1, 2, 4, 6, 8, 12, 16, 20, 24, 32, np_) if t <= np_})
qc = QuantumCircuit.from_qasm_file(os.path.join(args.qasm, f"qft_{args.qubits}.qasm"))
qc.remove_final_measurements()
qc.measure_all()


def best_ms(t, fusion):
    sim = AerSimulator(method="statevector", max_parallel_threads=t,
                       max_parallel_experiments=1, max_parallel_shots=1,
                       fusion_enable=fusion)
    tqc = transpile(qc, sim, optimization_level=0)
    sim.run(tqc, shots=1).result()
    times = []
    for _ in range(args.reps):
        res = sim.run(tqc, shots=1).result()
        times.append(res.results[0].time_taken * 1e3)
    return min(times)


path = os.path.join(args.out, "aer_nofusion.csv")
with open(path, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["threads", "fusion_on_ms", "fusion_off_ms"])
    for t in threads:
        row = [t, f"{best_ms(t, True):.1f}", f"{best_ms(t, False):.1f}"]
        w.writerow(row)
        f.flush()
        print(*row, sep=",", flush=True)
print("done:", path)
