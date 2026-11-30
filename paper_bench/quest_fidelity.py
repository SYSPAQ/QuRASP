import argparse, csv, json, os, subprocess, sys, tempfile
import numpy as np

ONE_Q = {"h", "x", "y", "z", "s", "t", "rx", "ry", "rz"}
TWO_Q = {"cx", "cz", "swap"}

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

def qasm(n, ops):
    lines = ["OPENQASM 2.0;", 'include "qelib1.inc";', f"qreg q[{n}];"]
    for name, qs, ps in ops:
        if name not in ONE_Q | TWO_Q:
            raise SystemExit(f"gate {name} is not supported by quest_bench")
        par = f"({','.join(repr(float(x)) for x in ps)})" if ps else ""
        lines.append(f"{name}{par} " + ",".join(f"q[{q}]" for q in qs) + ";")
    return "\n".join(lines) + "\n"

def run_quest(exe, rec, tmp):
    n = rec["n"]
    path = os.path.join(tmp, "c.qasm"); out = os.path.join(tmp, "state.txt")
    open(path, "w").write(qasm(n, rec["ops"]))
    mode = {"statevector": "sv", "density_matrix": "dmfull", "density_matrix_noisy": "dmfull"}[rec["mode"]]
    p = rec["p"] if rec["mode"] == "density_matrix_noisy" else 0.0
    subprocess.run([exe, path, mode, "cpu", "1", repr(p), "0", repr(2 * p), out],
                   check=True, stdout=subprocess.DEVNULL)
    v = np.loadtxt(out, ndmin=2)
    s = v[:, 0] + 1j * v[:, 1]
    return s if mode == "sv" else s.reshape(2 ** n, 2 ** n)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("export", nargs="?", default="fidelity_export.jsonl")
    ap.add_argument("--quest", default="compare/quest/bin/quest_bench_cpu")
    ap.add_argument("--csv", default="quest_fidelity_results.csv")
    args = ap.parse_args()
    if not os.path.exists(args.quest):
        sys.exit(f"{args.quest} not found: run compare/build_quest.sh first")

    rows = []
    with tempfile.TemporaryDirectory() as tmp, open(args.export) as f:
        for line in f:
            rec = json.loads(line)
            ours = np.array(rec["re"]) + 1j * np.array(rec["im"])
            if rec["mode"] != "statevector":
                ours = ours.reshape(2 ** rec["n"], 2 ** rec["n"])
            fid = fidelity(ours, run_quest(args.quest, rec, tmp))
            rows.append((rec["mode"], rec["workload"], rec["n"], rec["p"], fid))
            print(f"{rec['mode']:<21} {rec['workload']:<4} {rec['n']:>2} qubits  fidelity {fid:.10f}")

    with open(args.csv, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["mode", "workload", "qubits", "p", "reference", "fidelity"])
        for m, wl, n, p, fid in rows:
            w.writerow([m, wl, n, p, "QuEST", f"{fid:.10f}"])

    print("\nTable 3 (QuRASP vs QuEST):")
    for mode, label in [("statevector", "Noiseless, state vector"), ("density_matrix", "Noiseless, density matrix"),
                        ("density_matrix_noisy", "Noisy density matrix, minimum")]:
        fs = [r[4] for r in rows if r[0] == mode]
        if fs:
            print(f"  {label:<34} {min(fs):.10f}")
    for n in (2, 4):
        fs = [r[4] for r in rows if r[0] == "density_matrix_noisy" and r[1] == "qft" and r[2] == n]
        if fs:
            print(f"  Noisy density matrix, QFT {n} qubits vs. QuEST  {fs[0]:.10f}")
    print(f"Saved {args.csv}")

if __name__ == "__main__":
    main()
