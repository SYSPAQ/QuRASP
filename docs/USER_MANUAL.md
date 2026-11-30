# QuRASP User Manual

Version 1.0.0

1. [Installation](#1-installation)
2. [Running circuits from the command line](#2-running-circuits-from-the-command-line)
3. [Circuit JSON format](#3-circuit-json-format)
4. [Noise models](#4-noise-models)
5. [Rust API](#5-rust-api)
6. [Simulation methods](#6-simulation-methods)
7. [Performance settings](#7-performance-settings)
8. [Benchmark and verification programs](#8-benchmark-and-verification-programs)
9. [Program structure](#9-program-structure)
10. [Limitations](#10-limitations)

---

## 1. Installation

QuRASP is a Rust library with a command-line program. It needs the Rust toolchain, version 1.85 or
newer (Rust edition 2024).

```bash
curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh   # Linux / macOS; see rustup.rs for Windows
git clone https://github.com/SYSPAQ/QuRASP.git QuRASP && cd QuRASP                     # or unpack the archive
cargo build --release
cargo test --release
```

The first build downloads five dependencies from crates.io: `num-complex`, `rayon`, `rand`,
`serde` and `serde_json`. `.cargo/config.toml` compiles for the processor of the build machine
(`target-cpu=native`); remove that line to build a binary that runs on other machines.

To use QuRASP as a library in another Rust project:

```toml
[dependencies]
qurasp = { path = "../QuRASP" }
```

## 2. Running circuits from the command line

```bash
cargo run --release -- <circuit.json> [options]
cargo run --release -- --json-str '<json>' [options]
cargo run --release -- <script.rs>            # compiles and runs a Rust program that uses the API
cargo run --release                            # interactive menu
cargo run --release -- --help
```

| Option | Meaning | Default |
|---|---|---|
| `--out sim` | State-vector simulation: amplitudes and measurement counts | yes |
| `--out dm` | Density-matrix simulation: probabilities, purity, Bloch vectors | |
| `--out ascii`, `qasm2`, `qasm3`, `ir` | Print the circuit as a diagram, OpenQASM 2.0/3.0 or the intermediate representation | |
| `--shots N` | Number of measurement samples | 1024 |
| `--seed N` | Seed for sampling and noise; the same seed reproduces a run | random, printed |
| `--trace Q` | With `--out dm`: trace out qubit `Q` | |
| `--noise type:value` | Same noise after every gate: `depolarizing:p`, `bit_flip:p`, `phase_flip:p`, `amplitude_damping:gamma`, `phase_damping:lambda`, `readout:p` | none |
| `--noise-model file.json` | Noise model from a file (Section 4) | |
| `--no-opt` | Run the circuit exactly as written, without optimization passes | optimization on |
| `--json` | Print the result as JSON | |
| `--bloch file.svg` | Print each qubit's Bloch vector and draw the Bloch spheres | |

A Rust script is any file with a `main` function that uses the `qurasp` API (see
`examples/test_user_circuit.rs`). It is compiled in release mode under a temporary name in
`examples/`, run, and removed again; existing examples are never overwritten. This needs the
QuRASP source folder and Cargo.

Example:

```bash
cargo run --release -- test_circuit.json --shots 1000 --seed 7
cargo run --release -- test_circuit.json --out dm --noise depolarizing:0.01
cargo run --release -- test_circuit.json --out qasm2 > ghz.qasm
```

## 3. Circuit JSON format

```json
{
  "version": 1,
  "num_qubits": 3,
  "ops": [
    { "op": "h", "targets": [0] },
    { "op": "cx", "controls": [0], "targets": [1] },
    { "op": "ry", "targets": [2], "params": [0.5] },
    { "op": "measure", "qubit": 0, "cbit": 0 }
  ]
}
```

| Gate | Names | Qubits | Parameters |
|---|---|---|---|
| Hadamard | `h` | 1 target | |
| Pauli | `x`, `y`, `z` | 1 target | |
| Phase | `s`, `t` | 1 target | |
| Rotation | `rx`, `ry`, `rz` | 1 target | angle θ (radians) |
| Identity | `i`, `id`, `identity` | 1 target | |
| Controlled NOT | `cx`, `cnot` | 1 control, 1 target | |
| Toffoli | `ccx`, `toffoli` | 2 controls, 1 target | |
| Controlled Z | `cz` | 1 control, 1 target | |
| SWAP | `swap` | 2 targets | |
| Fredkin | `cswap`, `fredkin` | 1 control, 2 targets | |
| Measurement | `measure` | `qubit`, `cbit` | |

Single values can also be written as `"target"`, `"control"`, `"param"`, `"theta"` or `"angle"`.
Gate names are case-insensitive. Qubit 0 is the rightmost bit of a basis-state label (`|q2 q1 q0>`).
Invalid circuits are rejected with a message that names the operation and the problem.

## 4. Noise models

Noise is described by Kraus channels, applied after the gates they belong to. A density-matrix
simulation applies each channel exactly; a state-vector simulation samples one Kraus operator per
gate and shot (quantum trajectories).

| Channel | JSON kind | Parameters |
|---|---|---|
| Depolarizing, 1 qubit | `depolarizing` | `p`: X, Y, Z each with probability p/3 |
| Depolarizing, 2 qubits | `depolarizing` (in `all_2q` / `gate_noise_2q`) | `p`: each of the 15 non-identity Pauli pairs with probability p/15 |
| Bit flip | `bit_flip` | `p` |
| Phase flip | `phase_flip` | `p` |
| Bit-phase flip | `bit_phase_flip` | `p` |
| Amplitude damping | `amplitude_damping` | `gamma` |
| Phase damping | `phase_damping` | `lambda` |
| Pauli | `pauli` | `px`, `py`, `pz` |
| Thermal relaxation | `thermal_relaxation` | `t1`, `t2`, `time` |
| Custom | `"kind": "generic"` | `operators`: row-major Kraus matrices, elements `[re, im]` |

A model can put channels on every qubit (`all_1q`, `all_2q`), on one gate type and qubit
(`gate_noise_1q`, `gate_noise_2q`), and add readout errors (`default_readout`,
`readout_errors`). The format is shown in the README. Every channel is checked for
trace preservation, Σ K†K = I, when it is loaded.

When a model puts noise on gates, the optimization passes are not applied, because removing or
merging gates would change the amount of noise.

## 5. Rust API

```rust
use qurasp::{AmplitudeOutput, NoiseModel, QuantumCircuit, SimOptions};

let mut qc = QuantumCircuit::new(3);
qc.h(0).cx(0, 1).cx(1, 2);

let r = qc.simulate(1000);                               // state vector, 1000 shots
println!("{}", r.to_display_string());
let p = r.probability("111");

let opts = SimOptions::new().seed(7).optimize(true).amplitudes(AmplitudeOutput::Full);
let r = qc.simulate_with(1000, &opts);

let mut noise = NoiseModel::new();
noise.add_all_qubit_depolarizing(0.01).add_all_qubit_depolarizing_2q(0.02);
let rho = qc.simulate_dm_noisy(&noise, None);            // density matrix
println!("purity {}", rho.purity());
println!("<Z0> {}", rho.expectation_z(0));

let reduced = qc.simulate_dm(Some(2));                   // trace out qubit 2
let qasm = qc.to_qasm3();
let qc2 = QuantumCircuit::from_json_file("circuit.json").unwrap();
```

| Circuit methods | |
|---|---|
| Gates | `h`, `x`, `y`, `z`, `s`, `t`, `tdg`, `i`, `rx`, `ry`, `rz`, `cx`/`cnot`, `cz`, `swap`, `ccx`/`toffoli`, `mcx`, `cswap`/`fredkin`, `measure`, `measure_all` |
| Simulation | `simulate`, `simulate_with`, `simulate_noisy`, `simulate_noisy_with`, `simulate_dm`, `simulate_dm_with`, `simulate_dm_noisy`, `simulate_dm_noisy_with` |
| Output | `to_ascii`, `draw`, `to_qasm2`, `to_qasm3`, `to_json`, `to_ir`, `bloch_vectors`, `save_bloch_svg` |
| Input | `from_json`, `from_json_file`, `from_ir` |

| Result methods | |
|---|---|
| State vector | `amplitudes`, `counts`, `probability(label)`, `frequency(label)`, `fidelity(&other)`, `bloch_vectors`, `to_display_string` |
| Density matrix | `probabilities`, `purity`, `expectation_z(q)`, `fidelity_with_state(&sv)`, `bloch_vectors`, `to_display_string` |

`SimOptions`: `seed`, `optimize`, `amplitudes` (`Auto`: listed up to 20 qubits, `Full`, `None`),
`bloch`.

## 6. Simulation methods

**State vector.** An n-qubit state is stored as 2^n complex amplitudes (16 bytes each). A gate on
qubit q updates amplitude pairs whose indices differ in bit q; controlled gates update only the
pairs whose control bits are set. Updates are split across threads.

**Gate fusion.** From 14 qubits, consecutive gates acting on at most five qubits are multiplied
into one dense 2^k × 2^k matrix and applied in a single pass over the state. A cost model decides
whether merging two blocks is cheaper than applying them separately. SWAP gates are handled by
relabelling qubits. Fusion is used only for state vectors.

**Density matrix.** A state is stored as 4^n complex elements. Gates are applied as U ρ U†, and
noise channels as Σ K ρ K†.

**Optimization passes** (before simulation, on the intermediate representation): removal of
identities and zero-angle rotations, cancellation of self-inverse gate pairs, and merging of
consecutive rotations about the same axis.

## 7. Performance settings

| Setting | Effect |
|---|---|
| `RAYON_NUM_THREADS=N` | Number of threads (default: all logical cores) |
| `QURASP_CPU_FUSION=0` | Turn gate fusion off |
| `QURASP_CPU_FUSION_COSTS=10,11,12,14,22` | Fusion cost model: cost of a dense k-qubit pass (k = 1…5) in tenths of a 1-qubit pass. Measure it for a machine with `cargo run --release --example cpu_kernel_bench` |
| `target-cpu=native` in `.cargo/config.toml` | Vector instructions of the build machine (AVX2/FMA on recent x86 processors) |

Memory: a state vector needs 16 · 2^n bytes (4 GB at 28 qubits), a density matrix 16 · 4^n bytes
(256 MB at 12 qubits).

## 8. Benchmark and verification programs

| Program | Purpose |
|---|---|
| `cargo run --release --example test_run` | Reference test run; `cpc/test_run/run_test.sh` compares it with the expected output |
| `cargo test --release` | Unit and integration tests: every gate kernel, fused execution, density matrix, noise channels, JSON input |
| `cargo run --release --bin paper_bench_full -- [options]` | Timings of the paper's workloads |
| `cargo run --release --bin paper_fidelity_full -- [file] [p]` | Final states of the paper's circuits for the fidelity checks |
| `cargo run --release --bin paper_export_qasm -- <dir>` | The paper's circuits as OpenQASM 2 files |
| `python3 paper_bench/compare_fidelity.py` | Fidelity against Qiskit Aer |
| `python3 paper_bench/quest_fidelity.py` | Fidelity against QuEST (after `compare/build_quest.sh`) |
| `python3 paper_bench/aer_paper_bench.py` | Qiskit Aer timings on the same circuits |
| `./run_paper_benchmarks_full.sh [--quick]` | All of the paper's QuRASP experiments |
| `./run_aer_paper.sh [--quick]` | All of the paper's Qiskit Aer experiments |

`paper_bench_full` options:

| Option | Meaning | Default |
|---|---|---|
| `-r statevector` / `density_matrix` | Representation | `statevector` |
| `--circuit qft`, `rqc`, `hea`, `ghz`, `micro1q`, `micro2q`, `all` | Workload | `all` |
| `--qubits N[,N…]` | System sizes | |
| `--threads T[,T…]` | Thread counts | all cores |
| `--depth D` | RQC / HEA depth | 10 |
| `--micro-gates G` | Gates in the single-qubit and CX workloads | 200 |
| `--repeats R`, `--warmup W` | Measured runs and warm-up runs | 5, 1 |
| `--noise depolarizing --noise-rate p` | p after 1-qubit gates, 2p after 2-qubit gates | off |
| `--no-opt`, `--no-fusion` | Disable the optimization passes or gate fusion | |
| `--csv FILE` | Append one row per run | |

The timed region is the simulation call; the optimization passes run once before timing.
Noisy density-matrix runs execute the circuit as written.

## 9. Program structure

```
Input (JSON, CLI, Rust API)
  → frontend: parsing and validation           src/frontend/
  → intermediate representation (HIR)          src/ir/
  → optimization passes                         src/pass_manager/
  → gate fusion (state vector, ≥ 14 qubits)     src/fusion.rs, src/cpu/engine.rs
  → state vector or density matrix backend      src/cpu/
     with noise channels                        src/noise/
  → results, OpenQASM, diagrams                 src/backends/, src/representation/
```

## 10. Limitations

- Dense representations: memory grows as 2^n (state vector) and 4^n (density matrix).
- Mid-circuit measurements are simulated shot by shot.
- Multi-controlled X with more than two controls cannot be exported to OpenQASM 2.0.
- CPU only.
