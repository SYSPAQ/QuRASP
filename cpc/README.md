# Computer Physics Communications: program submission

This folder maps the requirements of the CPC Program Library to this package and contains the
reference test run.

| CPC requirement | Where |
|---|---|
| Program source code | `src/`, `examples/`, `tests/`, `Cargo.toml` |
| Open-source licence (Mendeley Data approved) | MIT, `LICENSE` |
| README: files, directory structure, installation and execution | `README.md` |
| Sample input and output of a comprehensive test run | `cpc/test_run/` (below) |
| User manual | `docs/USER_MANUAL.md` |
| Programs that reproduce the results in the paper | `run_paper_benchmarks_full.sh`, `run_aer_paper.sh`, `paper_bench/`, `compare/` |

## Program summary

| | |
|---|---|
| Program title | QuRASP (Quantum Rust Accelerated Simulation Platform) |
| Licensing provisions | MIT |
| Programming language | Rust (edition 2024, rustc ≥ 1.85) |
| Dependencies | num-complex, rayon, rand, serde, serde_json (downloaded by Cargo) |
| Operating systems | Linux, macOS, Windows; tested on Ubuntu 22.04 |
| Hardware | Any 64-bit CPU; multicore CPUs are used in parallel |
| Memory | 16 · 2^n bytes for an n-qubit state vector, 16 · 4^n bytes for a density matrix |

## Test run

Input: the circuits in `examples/test_run.rs`:

1. Bell state (state vector)
2. Three-qubit GHZ state
3. Quantum Fourier transform of |001> on three qubits
4. A 16-qubit layered circuit of 192 rotations and 45 CNOTs, executed through the gate-fusion
   path, with and without the optimization passes
5. Bell state as a density matrix, with a partial trace
6. Bell state with depolarizing noise (density matrix)
7. A single qubit with amplitude damping

Output: `cpc/test_run/expected_output.txt`. Every printed value is deterministic (amplitudes,
probabilities, purities, fidelities and expectation values; no sampling). Case 6 was also checked
against an independent NumPy calculation.

Run and compare (numbers must agree to within 1e-8):

```bash
./cpc/test_run/run_test.sh
```

Expected result: `TEST RUN PASSED`. On Windows, run
`cargo run --release --example test_run` and compare the output with
`cpc/test_run/expected_output.txt`.

Build time on a desktop CPU is about one minute; the test run takes less than a second.
