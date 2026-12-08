# Parallel scaling experiments

These scripts produce the strong-scaling, memory-bandwidth and hybrid-processor results of the
paper: the 28-qubit strong scaling of QuRASP, QuEST and Qiskit Aer, the effect of gate fusion on
thread scaling, the STREAM bandwidth ceiling, the comparison of performance and efficiency cores,
and the granularity of threading.

## Requirements

- Linux (the scripts use `nproc` and `taskset`), a C compiler for STREAM.
- QuEST, built once: `bash compare/build_quest.sh`.
- Qiskit Aer: `pip install qiskit qiskit-aer`.
- `QURASP_DIR` pointing to this repository (default `~/QuRASP`).
- The circuits as OpenQASM files: `cargo run --release --bin paper_export_qasm -- paper_qasm`
  (`03_quest_scaling.sh` does this automatically).

Close other programs while the experiments run.

## Run order

```bash
cd scaling
export QURASP_DIR=~/QuRASP
bash 00_machine_info.sh                          # 1 min    machine description
bash 02_stream.sh                                # 5 min    STREAM memory bandwidth
bash 01_qurasp_scaling.sh                        # 4-6 h    QuRASP, fusion on and off, granularity
bash 03_quest_scaling.sh                         # 2-4 h    QuEST
python3 04_aer_scaling.py --qasm $QURASP_DIR/paper_qasm   # 1-2 h    Qiskit Aer
python3 06_aer_fusion.py  --qasm $QURASP_DIR/paper_qasm   # 10 min   Qiskit Aer with fusion on and off
bash 07_hybrid_cores.sh                          # 5 min    performance cores vs all logical CPUs
python3 05_analyze.py                            # 1 s      summary tables and figure data
```

All results go to `results/`. `01` and `03` append to their CSV files, so an interrupted run can
be restarted (`03` skips finished points; delete a CSV to redo it). In `07_hybrid_cores.sh`,
set `PCORES` to the logical CPUs of the performance cores if they are not `0-15`
(`lscpu --extended` lists them).

## Outputs (`results/`)

| File | Content |
|---|---|
| `machine.txt` | processor, cores, caches, memory, compiler |
| `stream.csv` | STREAM copy, scale, add and triad bandwidth per thread count |
| `qurasp_scaling.csv` | QuRASP time, passes and gate counts per circuit, size and thread count |
| `quest_scaling.csv`, `aer_scaling.csv` | QuEST and Qiskit Aer time per circuit, size and thread count |
| `aer_nofusion.csv` | Qiskit Aer, 24-qubit QFT, with and without gate fusion |
| `thread_penalty.csv` | 24-qubit QFT: 16 threads on performance cores, 23 and 24 threads |
| `summary.md`, `figdata/` | speedup, parallel efficiency and memory traffic |

Memory traffic is estimated as passes × 32 × 2^n bytes (one read and one write of every
amplitude per pass). It is an upper bound, because controlled gates touch only part of the state.

## Correctness checks

The validation against closed-form results is a separate program:

```bash
cargo run --release --bin paper_validation -- --max-qubits 28 --out results/validation
```

It writes one CSV per check and `summary.md` with PASS or FAIL for each.
