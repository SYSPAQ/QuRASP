import argparse
import csv
import json
import sys
from itertools import product

import numpy as np

ONE_Q = ["h", "x", "y", "z", "s", "t", "rx", "ry", "rz"]
TWO_Q = ["cx", "cz", "swap"]

def gate_matrix(name, params):
    c, s = (np.cos(params[0] / 2), np.sin(params[0] / 2)) if params else (0, 0)
    return {
        "h": np.array([[1, 1], [1, -1]]) / np.sqrt(2),
        "x": np.array([[0, 1], [1, 0]]),
        "y": np.array([[0, -1j], [1j, 0]]),
        "z": np.diag([1, -1]),
        "s": np.diag([1, 1j]),
        "t": np.diag([1, np.exp(1j * np.pi / 4)]),
        "rx": np.array([[c, -1j * s], [-1j * s, c]]),
        "ry": np.array([[c, -s], [s, c]]),
        "rz": np.diag([np.exp(-1j * params[0] / 2), np.exp(1j * params[0] / 2)]) if params else None,

        "cx": np.array([[1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0], [0, 1, 0, 0]]),
        "cz": np.diag([1, 1, 1, -1]),
        "swap": np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]]),
    }[name].astype(complex)

def apply(psi, n, u, qubits):
    k = len(qubits)
    t = psi.reshape([2] * n)
    axes = [n - 1 - q for q in reversed(qubits)]
    t = np.moveaxis(t, axes, range(k)).reshape(2**k, -1)
    t = (u @ t).reshape([2] * k + [2] * (n - k))
    return np.moveaxis(t, range(k), axes).reshape(-1)

PAULI = {"I": np.eye(2), "X": gate_matrix("x", []), "Y": gate_matrix("y", []), "Z": gate_matrix("z", [])}

def pauli_channel(rho, n, qubits, p):
    k = len(qubits)
    out = (1 - p) * rho
    labels = [l for l in product("IXYZ", repeat=k) if set(l) != {"I"}]
    for lab in labels:
        m = np.array([[1]], dtype=complex)
        for ch in lab:
            m = np.kron(PAULI[ch], m)
        out += p / len(labels) * conj_apply(rho, n, m, qubits)
    return out

def conj_apply(rho, n, u, qubits):
    dim = 2**n
    r = np.array([apply(rho[:, j], n, u, qubits) for j in range(dim)]).T
    return np.array([apply(r[i, :].conj(), n, u, qubits) for i in range(dim)]).conj()

def numpy_reference(rec):
    n, p = rec["n"], rec["p"]
    if rec["mode"] == "statevector":
        psi = np.zeros(2**n, complex)
        psi[0] = 1
        for name, qubits, params in rec["ops"]:
            psi = apply(psi, n, gate_matrix(name, params), qubits)
        return psi
    rho = np.zeros((2**n, 2**n), complex)
    rho[0, 0] = 1
    for name, qubits, params in rec["ops"]:
        rho = conj_apply(rho, n, gate_matrix(name, params), qubits)
        if rec["mode"] == "density_matrix_noisy":
            rho = pauli_channel(rho, n, qubits, p if len(qubits) == 1 else 2 * p)
    return rho

def qiskit_reference(rec):
    from qiskit import QuantumCircuit, transpile
    from qiskit.quantum_info import DensityMatrix, Statevector
    from qiskit_aer import AerSimulator
    from qiskit_aer.noise import NoiseModel, depolarizing_error

    n, p = rec["n"], rec["p"]
    qc = QuantumCircuit(n)
    for name, qubits, params in rec["ops"]:
        getattr(qc, name)(*params, *qubits)
    if rec["mode"] == "statevector":
        return Statevector(qc).data
    if rec["mode"] == "density_matrix":
        return DensityMatrix(qc).data
    nm = NoiseModel()

    nm.add_all_qubit_quantum_error(depolarizing_error(4 * p / 3, 1), ONE_Q)
    nm.add_all_qubit_quantum_error(depolarizing_error(16 * (2 * p) / 15, 2), TWO_Q)
    qc.save_density_matrix()
    sim = AerSimulator(method="density_matrix", noise_model=nm)
    res = sim.run(transpile(qc, sim, optimization_level=0)).result()
    return np.asarray(res.data(0)["density_matrix"])

def psd_sqrt(m):
    w, v = np.linalg.eigh((m + m.conj().T) / 2)
    return (v * np.sqrt(np.clip(w, 0, None))) @ v.conj().T

def fidelity(a, b):
    if a.ndim == 1:
        return abs(np.vdot(a, b)) ** 2

    for rho in (a, b):
        if np.real(np.trace(rho @ rho)) > 1 - 1e-9:
            return float(np.real(np.trace(a @ b)))

    return float(np.sum(np.linalg.svd(psd_sqrt(a) @ psd_sqrt(b), compute_uv=False)) ** 2)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("export", nargs="?", default="fidelity_export.jsonl")
    ap.add_argument("--reference", choices=["qiskit", "numpy"], default="qiskit")
    ap.add_argument("--csv", default="fidelity_results.csv")
    args = ap.parse_args()
    ref = qiskit_reference if args.reference == "qiskit" else numpy_reference
    ref_name = "Qiskit Aer" if args.reference == "qiskit" else "numpy reference"

    rows = []
    with open(args.export) as f:
        for line in f:
            rec = json.loads(line)
            ours = np.array(rec["re"]) + 1j * np.array(rec["im"])
            if rec["mode"] != "statevector":
                d = 2 ** rec["n"]
                ours = ours.reshape(d, d)
            fid = fidelity(ours, ref(rec))
            rows.append((rec["mode"], rec["workload"], rec["n"], rec["p"], fid))
            print(f"{rec['mode']:<21} {rec['workload']:<4} {rec['n']:>2} qubits  fidelity {fid:.10f}")

    with open(args.csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["mode", "workload", "qubits", "p", "reference", "fidelity"])
        for m, wl, n, p, fid in rows:
            w.writerow([m, wl, n, p, ref_name, f"{fid:.10f}"])

    print(f"\nTable 3 (QuRASP vs {ref_name}):")
    for mode, label in [("statevector", "Noiseless, state vector"), ("density_matrix", "Noiseless, density matrix"),
                        ("density_matrix_noisy", "Noisy density matrix, minimum")]:
        fs = [r[4] for r in rows if r[0] == mode]
        if fs:
            print(f"  {label:<34} {min(fs):.10f}")
    for n in (2, 4):
        fs = [r[4] for r in rows if r[0] == "density_matrix_noisy" and r[1] == "qft" and r[2] == n]
        if fs:
            print(f"  Noisy density matrix, QFT {n} qubits    {fs[0]:.10f}")
    print(f"Saved {args.csv}")

if __name__ == "__main__":
    sys.exit(main())
