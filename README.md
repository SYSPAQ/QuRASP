<p align="center">
  <img src="docs/logo/qurasp_logo_card.png" alt="QuRASP: Quantum Rust Accelerated Simulation Platform" width="520">
</p>

# QuRASP

**Quantum Rust Accelerated Simulation Platform**: a quantum circuit simulator in Rust for
state-vector and density-matrix simulation, with Kraus noise channels, circuit optimization and
parallel execution on multicore CPUs.

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
![Rust 1.85+](https://img.shields.io/badge/rust-1.85%2B-orange.svg)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24681365.svg)](https://doi.org/10.5281/zenodo.24681365)

QuRASP represents a circuit once, in an intermediate representation, and runs it on either a pure
state (2^n amplitudes) or a mixed state (4^n density-matrix elements). Circuits come from the
Rust API, from JSON files or from the command line. Results agree with Qiskit Aer and QuEST to a
fidelity of 1.0000000000, with and without noise.

- **State vectors** up to the memory limit (28 qubits in 4 GB), with direct amplitude updates
- **Density matrices** with exact Kraus-channel noise: depolarizing, bit/phase flip, amplitude and
  phase damping, thermal relaxation, Pauli and custom channels, plus readout errors
- **Noisy state vectors** by quantum trajectories
- **Optimization passes**: gate cancellation, rotation merging, removal of identities
- **Gate fusion**: consecutive gates merged into dense blocks of up to five qubits, applied in one
  pass over the state with vectorized kernels
- **Parallel execution** with Rayon; results do not depend on the number of threads
- **Reproducible sampling** from a single seed
- **Output**: amplitudes, probabilities, counts, purity, expectation values, partial traces,
  Bloch vectors (SVG), OpenQASM 2.0/3.0, JSON and circuit diagrams

## Contents

- [Installation](#installation)
- [Quick start](#quick-start)
- [Noise model JSON](#noise-model-json)
- [Testing](#testing)
- [Reproducing the paper's results](#reproducing-the-papers-results)
- [Repository structure](#repository-structure)
- [Citation](#citation)
- [License](#license)

## Installation

Requirements: Rust 1.85 or newer ([rustup.rs](https://rustup.rs)). Tested on Ubuntu 22.04 with
rustc 1.97.1.

```bash
git clone https://github.com/SYSPAQ/QuRASP.git QuRASP
cd QuRASP
cargo build --release
```

The build compiles for the processor of the build machine (`target-cpu=native` in
`.cargo/config.toml`).

## Quick start

### Command line

```bash
cargo run --release -- test_circuit.json --shots 1000 --seed 7
```

```
=== Quantum Statevector Simulation (3 Qubits) ===

State Amplitudes & Probabilities:
|000> : 0.707107 + 0.000000i  (Prob: 50.0000%)
|111> : 0.707107 + 0.000000i  (Prob: 50.0000%)

Measurement Sampling (1000 Shots, seed 7):
...
```

| Example | Command |
|---|---|
| Density matrix with noise | `cargo run --release -- test_circuit.json --out dm --noise depolarizing:0.01` |
| Export to OpenQASM 2.0 | `cargo run --release -- test_circuit.json --out qasm2` |
| Circuit diagram | `cargo run --release -- test_circuit.json --out ascii` |
| Bloch spheres | `cargo run --release -- test_circuit.json --bloch spheres.svg` |
| Your own Rust program using the API | `cargo run --release -- my_circuit.rs` |
| All options | `cargo run --release -- --help` |

### Rust API

```rust
use qurasp::{NoiseModel, QuantumCircuit};

let mut qc = QuantumCircuit::new(3);
qc.h(0).cx(0, 1).cx(1, 2);

let result = qc.simulate(1000);
println!("{}", result.to_display_string());

let mut noise = NoiseModel::new();
noise.add_all_qubit_depolarizing(0.01).add_all_qubit_depolarizing_2q(0.02);
let rho = qc.simulate_dm_noisy(&noise, None);
println!("purity = {:.6}", rho.purity());
```

More examples: `cargo run --release --example bell_state` (also `ghz_state`, `bloch_demo`, and
`qft`, which asks for a number of qubits and a basis state and prints its quantum Fourier transform).
The full command-line reference, JSON circuit format, API and method descriptions are in the
[user manual](docs/USER_MANUAL.md).

## Noise model JSON

`--noise-model <file.json>` loads a noise model. Named channels need only their parameters.

```json
{
  "all_1q": [
    { "kind": { "depolarizing": { "p": 0.01 } } },
    { "kind": { "amplitude_damping": { "gamma": 0.002 } } }
  ],
  "all_2q": [
    { "kind": { "depolarizing": { "p": 0.02 } } }
  ],
  "gate_noise_1q": [
    { "gate": "H", "qubit": 0, "channel": { "kind": { "phase_flip": { "p": 0.05 } } } }
  ],
  "gate_noise_2q": [
    { "gate": "CX", "qubits": [0, 1], "channel": { "kind": { "depolarizing": { "p": 0.04 } } } }
  ],
  "default_readout": { "p0_given_1": 0.02, "p1_given_0": 0.01 },
  "readout_errors": { "0": { "p0_given_1": 0.03, "p1_given_0": 0.015 } }
}
```

Kinds: `depolarizing {p}`, `bit_flip {p}`, `phase_flip {p}`, `bit_phase_flip {p}`,
`amplitude_damping {gamma}`, `phase_damping {lambda}`, `pauli {px, py, pz}`,
`thermal_relaxation {t1, t2, time}`. A custom channel lists its Kraus operators, row-major,
each element as `[re, im]`:

```json
{ "kind": "generic",
  "operators": [ [[0.948683, 0], [0, 0], [0, 0], [0.948683, 0]],
                 [[0, 0], [0.316228, 0], [0.316228, 0], [0, 0]] ] }
```

## Testing

```bash
cargo test --release            # unit and integration tests
./test_run/run_test.sh          # reference test run against test_run/expected_output.txt
```

The tests check every gate kernel against reference matrices, fused against unfused execution,
density-matrix results, the noise channels, measurement and sampling, and JSON input.

## Reproducing the paper's results

| Step | Command | Time |
|---|---|---|
| Correctness checks against closed-form results | `cargo run --release --bin paper_validation -- --max-qubits 28` | 3–4 min |
| QuRASP experiments (state vector and density matrix scaling, workloads, noise, optimization; Figs. 2–8) | `./run_paper_benchmarks_full.sh` | 1.5–2 h |
| Quick check at small sizes | `./run_paper_benchmarks_full.sh --quick` | minutes |
| Qiskit Aer on the identical circuits | `./run_aer_paper.sh` | 30–45 min |
| Fidelity against QuEST | `compare/build_quest.sh`, then `cargo run --release --bin paper_fidelity_full` and `python3 paper_bench/quest_fidelity.py fidelity_export.jsonl` | minutes |
| Strong scaling, memory bandwidth, gate fusion and hybrid cores (Figs. 9–11) | see [scaling/README.md](scaling/README.md) | 8–12 h |

Results go to `bench_results_paper_full/<date_time>/` and `scaling/results/`. The comparisons need Python 3 with
`numpy`, `qiskit` and `qiskit-aer`; QuEST needs `git`, `cmake` and a C++17 compiler. The
experiments in the paper ran on an Intel Core i9-12900F (8 performance and 8 efficiency cores, 24 logical CPUs, 64 GB) under Ubuntu 22.04.

## Repository structure

```
QuRASP/
├── src/
│   ├── frontend/          JSON input, validation, lowering
│   ├── ir/                intermediate representation
│   ├── pass_manager/      optimization passes
│   ├── fusion.rs          gate fusion into dense blocks
│   ├── cpu/               state vector, density matrix, gate kernels, execution engine
│   ├── noise/             Kraus channels and noise models
│   ├── backends/          simulation drivers, OpenQASM 2/3, diagrams, IR output
│   ├── representation/    basis-state labels, Bloch vectors
│   ├── circuit/           QuantumCircuit API
│   ├── bin/               benchmark programs for the paper
│   ├── lib.rs
│   └── main.rs            command-line program
├── examples/              example programs and the reference test run
├── tests/                 integration tests
├── docs/                 user manual (USER_MANUAL.md) and logo files
├── test_run/              reference test run and its expected output
├── scaling/               strong scaling, memory bandwidth and hybrid-core experiments
├── paper_bench/           paper workloads, fidelity checks, Aer timing, tables
├── compare/               QuEST build script and comparison program
├── run_paper_benchmarks_full.sh
├── run_aer_paper.sh
├── test_circuit.json      sample input
├── CITATION.cff
├── AUTHORS.md
└── LICENSE
```

## Citation

If you use QuRASP in your research, please cite the software:

> R. Bantupalli, A. Deshmukh, S. Muttadi, K. Sutradhar, B. Halavar, QuRASP: Quantum Rust
> Accelerated Simulation Platform, version 1.0.0 (2026). Zenodo.
> https://doi.org/10.5281/zenodo.24681365

Source code: https://github.com/SYSPAQ/QuRASP

## License

MIT. See [`LICENSE`](LICENSE). The authors and contributors are listed in [`AUTHORS.md`](AUTHORS.md).
