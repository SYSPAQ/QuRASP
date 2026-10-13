# Quantum Circuit Simulator in Rust

A modular and high-performance quantum circuit simulator written entirely in **Rust**. The simulator supports both **Statevector** and **Density Matrix** representations, featuring an extensible backend architecture, efficient bit-manipulation based gate implementations, circuit abstraction through an Intermediate Representation (HIR), measurement, subsystem reduction via partial trace, reusable scratch buffers, and parallel gate execution using Rayon.

The project is designed with a focus on **performance, extensibility, memory safety, and clean simulator architecture**, making it suitable for quantum algorithm development, simulator research, and future integration of noisy quantum computation.

---

# Features

## Statevector Simulation

- Efficient statevector representation
- Pure state initialization
- Arbitrary basis state initialization
- Quantum circuit execution
- Optimized bitwise gate application
- Pair-wise amplitude updates
- Full state measurement
- Reusable scratch-buffer based gate execution
- Parallel gate execution using Rayon

---

## Density Matrix Simulation

- Pure state → Density matrix conversion
- Density matrix evolution
- Partial trace
- Reduced density matrices
- Generic backend support
- Reusable scratch-buffer based operations
- Parallel density-matrix operations using Rayon
- Foundation for future noisy simulation

---

# Circuit Infrastructure

- High-Level Intermediate Representation (HIR)
- Generic backend architecture
- Gate dispatcher
- Circuit execution engine
- Pass manager
- Backend-independent execution pipeline
- Separation between circuit representation and state representation

---

# Implemented Quantum Gates

## Single-Qubit Gates

- Identity (I)
- Hadamard (H)
- Pauli-X
- Pauli-Y
- Pauli-Z
- S
- T

---

## Rotation Gates

- RX
- RY
- RZ

---

## Controlled Gates

- Controlled-X (CNOT)
- Controlled-Z
- Controlled-SWAP (Fredkin Gate)

---

# Density Matrix Operations

- Pure state construction

$$
\rho = |\psi\rangle\langle\psi|
$$

- Density matrix evolution

$$
\rho' = U\rho U^\dagger
$$

- Partial trace

$$
\rho_A=\mathrm{Tr}_B(\rho)
$$

- Reduced density matrices

---

# Simulator Architecture

The simulator uses a layered architecture separating circuit construction, intermediate representation, execution, backend abstraction, and quantum-state representation.

```text
                 User Input
                      │
                      ▼
              Circuit Construction
                      │
                      ▼
             High-Level IR (HIR)
                      │
                      ▼
                Pass Manager
                      │
                      ▼
             Generic Backend<T>
                      │
        ┌─────────────┴─────────────┐
        │                           │
        ▼                           ▼
  StateVector                DensityMatrix
        │                           │
        └─────────────┬─────────────┘
                      │
                      ▼
                 Gate Execution
                      │
             ┌────────┴────────┐
             │                 │
             ▼                 ▼
        Sequential          Rayon
         Execution        Parallelism
```

---

# Backend Design

The simulator uses a generic backend architecture.

```text
Backend<T>
```

where `T` implements a common quantum state interface.

Supported state representations:

- StateVector
- DensityMatrix

This allows the same execution engine to operate on different quantum state representations without modifying the circuit execution logic.

The architecture therefore separates:

```text
Circuit
   ↓
HIR
   ↓
Execution
   ↓
Quantum State
```

from the actual representation of the quantum state.

---

# Project Structure

```text
src/
│
├── backend/
│   ├── backend.rs
│   ├── quantum_backend.rs
│   └── quantum_state.rs
│
├── circuit/
│
├── execution/
│
├── ir/
│
├── pass_manager/
│
├── state_vector/
│
├── density_matrix/
│
├── gates/
│   ├── h/
│   ├── x/
│   ├── y/
│   ├── z/
│   ├── s/
│   ├── t/
│   ├── rx/
│   ├── ry/
│   ├── rz/
│   ├── cnot/
│   ├── cz/
│   └── cswap/
│
├── measurement/
│
└── representation/
```

---

# Mathematical Formalism

## Statevector

The simulator represents an n-qubit pure quantum state as

$$
|\psi\rangle= \sum_{i=0}^{2^n-1} \alpha_i|i\rangle
$$

where:

- amplitudes are stored in a contiguous vector
- little-endian qubit ordering is used
- amplitudes are represented using complex floating-point values

The statevector contains:

$$
2^n
$$

complex amplitudes.

---

## Density Matrix

Mixed and reduced states are represented as

$$
\rho= |\psi\rangle\langle\psi|
$$

for pure states and evolve according to

$$
\rho' = U\rho U^\dagger.
$$

Density matrices are stored as a flattened row-major vector.

For an n-qubit system, the density matrix has dimensions

$$
2^n \times 2^n
$$

and therefore contains

$$
4^n
$$

complex elements.

---

# Optimization Techniques

The simulator uses multiple optimization techniques:

- Bitwise index manipulation
- Pair-wise amplitude updates
- Flattened memory layout
- Cache-friendly contiguous vectors
- Generic backend dispatch
- Matrix-free gate application
- Direct density matrix evolution without constructing full superoperators
- Reusable scratch buffers
- Adaptive sequential/parallel execution
- Rayon-based multi-threaded execution

The performance optimization was developed in **two major levels**.

---

# Level 1 Optimization — Reusable Scratch Buffers

## Problem

The initial gate implementation allocated a new:

```rust
Vec<Complex<f64>>
```

every time a gate required an output buffer.

For a circuit containing many gates, this resulted in repeated memory allocation and deallocation.

Conceptually, the execution looked like:

```text
Gate
 ↓
Allocate Vec<Complex<f64>>
 ↓
Perform operation
 ↓
Replace state
 ↓
Deallocate buffer
```

Although the quantum operation itself could be efficient, repeatedly allocating a large vector introduced unnecessary memory-management overhead.

---

## Scratch Buffer Optimization

The simulator was changed so that a reusable scratch buffer is passed into gate implementations.

Instead of allocating a new buffer inside every gate:

```rust
gate(
    &mut statevector,
    &mut scratch,
    target
);
```

the same buffer can be reused across subsequent gates.

The gate writes its result into the scratch buffer.

Once the operation is complete, the statevector and scratch buffer are swapped:

```rust
std::mem::swap(
    &mut sv.amplitude,
    scratch
);
```

The previous statevector memory is therefore reused as the scratch buffer for the next operation.

The same principle is applied to density-matrix operations.

---

## Previous Approach

```text
Gate 1
  │
  ├── Allocate Vec
  ├── Perform operation
  ├── Replace state
  └── Free Vec

Gate 2
  │
  ├── Allocate Vec
  ├── Perform operation
  ├── Replace state
  └── Free Vec

Gate 3
  │
  ├── Allocate Vec
  ├── Perform operation
  ├── Replace state
  └── Free Vec
```

---

## Scratch Buffer Approach

```text
              Reusable Scratch Buffer
                       │
                       ▼
Gate 1 ─────────────► Compute
                       │
                       ▼
                     Swap
                       │
                       ▼
Gate 2 ─────────────► Compute
                       │
                       ▼
                     Swap
                       │
                       ▼
Gate 3 ─────────────► Compute
```

This significantly reduces repeated memory allocation overhead and allows already allocated memory to be reused throughout circuit execution.

---

# Level 2 Optimization — Rayon Parallelism

After reducing the overhead caused by repeated memory allocation, the next optimization was **parallel execution**.

The simulator uses the Rust **Rayon** library to distribute independent portions of gate computations across multiple CPU threads.

For sufficiently large statevectors, amplitude operations can be divided into independent blocks.

For example:

```rust
sv.amplitude
    .par_chunks_mut(block_size)
    .for_each(|block| {
        // Process independent amplitude block
    });
```

For gates that use a separate scratch buffer:

```rust
sv.amplitude
    .par_chunks(block_size)
    .zip(scratch.par_chunks_mut(block_size))
    .for_each(|(input, output)| {
        // Process independent input/output blocks
    });
```

This allows multiple portions of the statevector to be processed concurrently.

---

# Why the Parallelization Is Safe

The simulator relies on Rust's ownership and borrowing model together with Rayon.

The statevector is divided into disjoint chunks:

```text
Statevector
┌────────┬────────┬────────┬────────┐
│ Block 0│ Block 1│ Block 2│ Block 3│
└────────┴────────┴────────┴────────┘
    │        │        │        │
   T1       T2       T3       T4
```

Each thread receives exclusive access to its own section.

Because the chunks are disjoint, the threads do not simultaneously mutate the same memory location.

This provides data-parallel execution while retaining Rust's memory-safety guarantees.

---

# Adaptive Sequential and Parallel Execution

Parallelism introduces some overhead, particularly for small statevectors.

Therefore, the simulator uses a threshold:

```rust
const PARALLEL_THRESHOLD: usize = 1 << 12;
```

For smaller statevectors, sequential execution is used.

For sufficiently large statevectors, Rayon is used.

Conceptually:

```text
                  Statevector Size
                         │
                         ▼
                ┌─────────────────┐
                │ > Threshold ?   │
                └────────┬────────┘
                         │
                ┌────────┴────────┐
                │                 │
               No                Yes
                │                 │
                ▼                 ▼
           Sequential           Rayon
            Execution         Parallelism
```

This avoids unnecessary parallelization overhead for small workloads.

---

# Gate-Level Optimization

The simulator avoids constructing full \(2^n \times 2^n\) gate matrices for statevector operations whenever possible.

Instead, gates directly manipulate the amplitudes affected by the target qubit.

For a single-qubit gate, the target bit determines which amplitudes form a pair.

For example, for:

```text
target = 1
```

an 8-element statevector contains the following pairs:

```text
(0, 2)
(1, 3)
(4, 6)
(5, 7)
```

The gate can therefore directly update each pair:

```text
(a, b)
```

rather than constructing a full matrix representation.

This reduces unnecessary computation and memory usage.

---

# Bitwise Statevector Indexing

The simulator uses bitwise operations to identify the target-qubit state.

For a target qubit `q`:

```rust
let mask = 1usize << q;
```

The target bit can then be tested using:

```rust
(i & mask) != 0
```

This allows gate implementations to determine whether an amplitude corresponds to the \(|0\rangle\) or \(|1\rangle\) state of the target qubit without converting indices into binary strings.

---

# Memory Layout

## Statevector

Statevectors are stored as:

```rust
Vec<Complex<f64>>
```

For \(n\) qubits:

$$
\text{number of amplitudes}=2^n
$$

The amplitudes are stored contiguously in memory.

This provides efficient:

- Indexing
- Iteration
- Chunking
- Cache utilization
- Parallel processing

---

## Density Matrix

Density matrices are stored as a flattened row-major vector:

```rust
Vec<Complex<f64>>
```

For:

$$
D=2^n
$$

the matrix contains:

$$
D^2=4^n
$$

complex elements.

The exponential memory requirement means density-matrix simulation becomes impractical at substantially smaller qubit counts than statevector simulation.

---

# Density Matrix Evolution

For a quantum operation \(U\), the density matrix is evolved as:

$$
\rho'=U\rho U^\dagger
$$

The implementation avoids constructing an explicit full superoperator.

Instead, gate-specific mathematical transformations are applied directly to the flattened density matrix.

For diagonal gates such as Z, CZ, and RZ, individual density-matrix elements can be transformed directly using appropriate row and column phases.

For gates such as X and Y, the relevant rows and columns are mapped using bitwise index transformations.

This provides a matrix-free approach to density-matrix evolution.

---

# Example Workflow

Choose a representation:

```text
Choose Representation

1. StateVector
2. Density Matrix
```

Construct a circuit:

```text
H 0
CX 0 1
RZ 1 1.5708
```

The circuit is processed through:

```text
User Circuit
     ↓
Circuit Construction
     ↓
HIR
     ↓
Pass Manager
     ↓
Generic Backend
     ↓
Gate Execution
     ↓
StateVector / DensityMatrix
```

Execute:

```text
execute(circuit, backend)
```

The statevector backend can produce:

- Final statevector
- Measurement probabilities

The density-matrix backend can produce:

- Final density matrix
- Reduced density matrices
- Partial traces

---

# Benchmarking

The simulator was benchmarked using a **20-qubit circuit containing approximately 100 gates**.

The benchmark compared the optimized single-threaded implementation with the Rayon-based parallel implementation.

## Benchmark Configuration

```text
Qubits:          20
Gates:           100
Representation:  StateVector
```

---

## Optimized Single-Threaded Implementation

Average execution time:

```text
552.7 ms
```

---

## Rayon Parallel Implementation

Average execution time:

```text
105.9 ms
```

---

## Measured Speedup

The approximate speedup is:

$$
\text{Speedup}
=
\frac{552.7}{105.9}
\approx 5.22\times
$$

Therefore, under the benchmark configuration, the Rayon implementation achieved approximately:

> **5.2× speedup over the optimized single-threaded implementation.**

---

# Optimization Progression

The performance improvements can be summarized as:

```text
Initial Implementation
        │
        ▼
Direct Gate Operations
        │
        ▼
Reusable Scratch Buffers
        │
        ▼
Reduced Allocation Overhead
        │
        ▼
Rayon Parallel Execution
        │
        ▼
Multi-threaded Gate Processing
        │
        ▼
~5.2× Speedup
```

The optimization process therefore consists of two major levels.

## Level 1 — Memory Optimization

```text
Repeated Vec Allocation
          ↓
Reusable Scratch Buffer
          ↓
Buffer Reuse + Swap
          ↓
Reduced Allocation Overhead
```

## Level 2 — Computational Parallelization

```text
Sequential Gate Execution
          ↓
Identify Independent Work
          ↓
Partition Into Chunks
          ↓
Rayon Parallel Execution
          ↓
Multi-threaded Simulation
```

---

# Performance Considerations

Simulator performance depends on:

- Number of qubits
- Number of gates
- Gate type
- Target-qubit position
- State representation
- CPU architecture
- Number of CPU cores
- Memory bandwidth
- Rayon scheduling overhead
- Statevector size
- Density-matrix size

For statevector simulation:

$$
O(2^n)
$$

memory is required.

For density-matrix simulation:

$$
O(4^n)
$$

memory is required.

Therefore, density-matrix simulation reaches memory limitations significantly earlier than statevector simulation.

---

# Current Capabilities

The simulator currently provides:

1. Statevector simulation
2. Density matrix simulation
3. Generic backend architecture
4. Measurement
5. Partial trace
6. Efficient bitwise gate implementations
7. Circuit abstraction through HIR
8. Reusable scratch-buffer optimization
9. Rayon-based parallel execution
10. Sequential/parallel adaptive execution
11. Matrix-free statevector gate application
12. Direct density-matrix evolution
13. Memory-safe concurrent execution

---

# Planned Features

- Noise models (Kraus operators)
- Mixed-state initialization
- Quantum channels
- OpenQASM parser
- OpenQASM export
- Expectation value computation
- SIMD optimizations
- GPU acceleration
- Tensor-network simulation
- Advanced circuit optimization passes
- More controlled and multi-qubit gates
- Extended benchmark suite
- Benchmark suite against Qiskit Aer and QuEST

---

# Build

```bash
cargo build --release
```

For optimized execution:

```bash
cargo run --release
```

---

# Requirements

- Rust (stable)
- Cargo
- `num-complex`
- Rayon

---

# Dependencies

The core external dependencies include:

```toml
num-complex
rayon
```

`num-complex` provides complex-number arithmetic through:

```rust
Complex<f64>
```

Rayon provides data-parallel execution across CPU threads.

---

# Memory Safety

A major design goal of the project is to use Rust's ownership and borrowing model to provide safe quantum-state manipulation.

The parallel implementation uses Rayon while maintaining Rust's guarantees against:

- Data races
- Invalid mutable aliasing
- Use-after-free
- Manual memory-management errors

Independent portions of the statevector or density matrix are processed independently by worker threads.

The simulator therefore combines:

```text
Rust Memory Safety
        +
Ownership and Borrowing
        +
Data Parallelism
        +
Quantum Simulation
```

---

# Example Circuit

A simple Bell-state circuit can be represented as:

```text
H 0
CX 0 1
```

Starting from:

$$
|00\rangle
$$

the Hadamard operation produces:

$$
\frac{|00\rangle+|10\rangle}{\sqrt{2}}
$$

followed by CNOT:

$$
\frac{|00\rangle+|11\rangle}{\sqrt{2}}
$$

The simulator can represent this state using either the statevector representation or the equivalent density-matrix representation.

---

# Validation

The simulator has been tested using standard quantum circuits and operations involving:

- Hadamard gates
- Pauli-X
- Pauli-Y
- Pauli-Z
- S gates
- T gates
- RX
- RY
- RZ
- Controlled operations
- Statevector evolution
- Density matrix evolution
- Partial trace
- Measurement

The implementation is additionally benchmarked against established quantum simulation frameworks as part of the simulator's performance evaluation.

---

# Research Direction

The simulator is designed not only as a quantum programming project but also as a foundation for experimentation with quantum simulation techniques.

The architecture provides separate layers for:

```text
Circuit Representation
        ↓
Intermediate Representation
        ↓
Execution
        ↓
Backend
        ↓
Quantum State Representation
```

This separation makes it possible to experiment with different state representations and execution strategies without redesigning the entire simulator.

The current implementation provides a foundation for future research into:

- Parallel quantum simulation
- Memory-efficient simulation
- Noise simulation
- Alternative state representations
- SIMD acceleration
- GPU-based simulation
- Tensor-network simulation
- Hybrid simulation techniques

---

# Project Goals

## 1. Correctness

Implement quantum operations according to their mathematical definitions.

## 2. Performance

Reduce unnecessary memory allocation and exploit CPU parallelism.

## 3. Modularity

Keep circuit construction, representation, execution, and backend implementations separated.

## 4. Extensibility

Make it possible to add new state representations, gates, optimizations, and noise models.

## 5. Systems-Level Quantum Computing

Explore how a systems programming language such as Rust can be used to implement efficient quantum simulation infrastructure.

---

# Project Status

The simulator has progressed from a basic quantum-state implementation into a layered simulation framework with multiple state representations and optimization levels.

```text
                         Quantum Simulator
                                │
                ┌───────────────┴───────────────┐
                │                               │
           StateVector                    DensityMatrix
                │                               │
                ▼                               ▼
         Gate Execution                   Gate Execution
                │                               │
        ┌───────┴───────┐               ┌───────┴───────┐
        │               │               │               │
        ▼               ▼               ▼               ▼
   Sequential        Rayon         Sequential        Rayon
   Execution        Parallelism    Execution        Parallelism
        │               │               │               │
        └───────┬───────┘               └───────┬───────┘
                │                               │
                └───────────────┬───────────────┘
                                ▼
                       Reusable Scratch
                           Buffers
                                │
                                ▼
                       Optimized Execution
```

The architecture combines:

- Layered circuit infrastructure
- HIR-based circuit representation
- Generic backend design
- Statevector simulation
- Density-matrix simulation
- Partial trace
- Measurement
- Memory reuse
- Bitwise gate operations
- CPU parallelism

---

# Benchmark Summary

For a 20-qubit circuit containing approximately 100 gates:

| Implementation | Average Execution Time |
|---|---:|
| Optimized single-threaded | **552.7 ms** |
| Rayon parallel | **105.9 ms** |
| Approximate speedup | **~5.2×** |

The result demonstrates the impact of combining **reusable memory buffers** with **data-parallel execution** in quantum-state simulation.

---

# License

This project is released under the **MIT License**.

---

# Acknowledgements

This simulator was developed as a systems-oriented quantum computing project with an emphasis on:

- Efficient quantum-state simulation
- Rust memory safety
- Modular simulator architecture
- Intermediate representations
- Memory reuse
- CPU parallelism
- Extensibility toward noisy quantum computation

The project combines concepts from **quantum computing, numerical simulation, systems programming, memory optimization, and parallel computing** to build a modular quantum circuit simulator from the ground up.

---

# About

We present a memory-safe quantum circuit simulator in Rust, leveraging its ownership model to prevent data races while maintaining a modular design.

It supports core quantum operations and validates correctness through standard circuit execution, forming a foundation for scalable and concurrent simulation.

The simulator combines:

```text
Quantum Computing
        +
Rust Systems Programming
        +
Intermediate Representations
        +
Memory Optimization
        +
Parallel Computing
```

with the goal of providing a foundation for high-performance quantum simulation and future research into scalable simulation techniques.

---


# Final Project Summary

This project implements a modular quantum circuit simulator entirely in Rust with support for both pure-state and mixed-state simulation.

Its architecture separates circuit construction from execution through a High-Level Intermediate Representation and generic backend abstraction.

The simulator implements efficient bitwise gate operations and direct density-matrix evolution while avoiding unnecessary full matrix construction.

Two major optimization levels have been introduced.

### Level 1 — Reusable Memory

Repeated allocation of `Vec<Complex<f64>>` buffers was replaced with reusable scratch buffers passed directly to gate implementations and exchanged using buffer swapping.

This reduces repeated memory allocation and allows the simulator to reuse previously allocated memory throughout circuit execution.

### Level 2 — Parallel Execution

Independent gate computations were partitioned using Rayon, allowing multiple CPU threads to process portions of the statevector concurrently.

For a 20-qubit circuit containing approximately 100 gates:

- Optimized single-threaded execution: **552.7 ms average**
- Rayon parallel execution: **105.9 ms average**
- Approximate speedup: **5.2×**

The resulting simulator provides a foundation for further work in:

- Quantum simulation
- Parallel quantum computing
- Memory-efficient simulation
- Noise modeling
- SIMD acceleration
- GPU acceleration
- Tensor-network methods
- Quantum simulation research






# How to Use the Simulator

Welcome to the **Quantum Circuit Simulator** guide! Whether you are a beginner taking your first steps in quantum computing or an experienced researcher testing quantum algorithms, this section provides a complete, step-by-step walkthrough for building, simulating, optimizing, and exporting quantum circuits in Rust.

The simulator API is designed around a **fluent, method-chaining builder pattern**, allowing you to build intuition through experimental observation.

---

## 1. Quickstart & Basic Circuit Initialization

All quantum circuits start with `QuantumCircuit::new(num_qubits)`. When created, the circuit automatically initializes the quantum system in the ground basis state $|00\dots0\rangle$.

```rust
use quantum_sim::QuantumCircuit;

fn main() {
    // Initialize a 2-qubit quantum circuit in the |00> ground state
    let mut qc: QuantumCircuit = QuantumCircuit::new(2);

    // Apply gates fluently
    qc.h(0)
      .cx(0, 1);

    // Render ASCII diagram
    qc.draw();
}
```

### Classical Bits Initialization
If your circuit requires classical registers for measurement outcomes:

```rust
// Create a circuit with 2 qubits and 2 classical bits
let mut qc = QuantumCircuit::with_cbits(2, 2);
```

---

## 2. Applying Quantum Gates

The simulator supports a full suite of single-qubit, parameterized rotation, and multi-qubit controlled gates.

### Single-Qubit Gates

| Gate | Function | Description | Example |
|---|---|---|---|
| **Hadamard** | `.h(target)` | Creates equal superposition ($\|0\rangle \to \frac{\|0\rangle + \|1\rangle}{\sqrt{2}}$) | `qc.h(0);` |
| **Pauli-X** | `.x(target)` | Quantum NOT / Bit-flip ($\|0\rangle \leftrightarrow \|1\rangle$) | `qc.x(0);` |
| **Pauli-Y** | `.y(target)` | Bit and phase flip ($\|0\rangle \to i\|1\rangle, \|1\rangle \to -i\|0\rangle$) | `qc.y(0);` |
| **Pauli-Z** | `.z(target)` | Phase flip ($\|1\rangle \to -\|1\rangle$) | `qc.z(0);` |
| **S Phase** | `.s(target)` | $\pi/2$ phase shift ($\|1\rangle \to i\|1\rangle$) | `qc.s(0);` |
| **S Dagger** | `.sdg(target)` | $-\pi/2$ phase shift ($\|1\rangle \to -i\|1\rangle$) | `qc.sdg(0);` |
| **T Phase** | `.t(target)` | $\pi/4$ phase shift ($\|1\rangle \to e^{i\pi/4}\|1\rangle$) | `qc.t(0);` |
| **T Dagger** | `.tdg(target)` | $-\pi/4$ phase shift ($\|1\rangle \to e^{-i\pi/4}\|1\rangle$) | `qc.tdg(0);` |
| **Identity** | `.i(target)` | No-op / Idle gate | `qc.i(0);` |

### Parameterized Rotation Gates

Continuous rotations around Bloch sphere axes using an angle $\theta$ (in radians):

```rust
use std::f64::consts::PI;

qc.rx(0, PI / 2.0); // Rx rotation by pi/2
qc.ry(0, PI / 4.0); // Ry rotation by pi/4
qc.rz(0, PI);       // Rz rotation by pi
```

### Multi-Qubit & Controlled Gates

| Gate | Function | Description | Example |
|---|---|---|---|
| **CNOT / CX** | `.cx(control, target)` or `.cnot(control, target)` | Flips target qubit if control is $\|1\rangle$ | `qc.cx(0, 1);` |
| **Controlled-Z** | `.cz(control, target)` | Applies Z flip if both qubits are $\|1\rangle$ | `qc.cz(0, 1);` |
| **SWAP** | `.swap(qubit1, qubit2)` | Swaps quantum states of two qubits | `qc.swap(0, 1);` |
| **CSWAP (Fredkin)** | `.cswap(control, target1, target2)` or `.fredkin(...)` | Swaps two targets if control is $\|1\rangle$ | `qc.cswap(0, 1, 2);` |
| **Toffoli** | `.toffoli(control1, control2, target)` | Flips target if both controls are $\|1\rangle$ | `qc.toffoli(0, 1, 2);` |

---

## 3. Simulation Engines

The simulator provides two complementary simulation backends depending on whether you need pure state vector tracking or mixed-state density matrix analysis.

### Engine 1: Pure StateVector Simulation (`simulate`)

Use `.simulate(shots)` to evolve the dense statevector $|\psi\rangle$.

- **`shots = 0`**: Computes exact complex amplitudes and analytical state probabilities $P_i = |\alpha_i|^2$ without random sampling.
- **`shots > 0`**: Performs probabilistic measurement collapse over $N$ repeated physical trials according to the Born Rule.

```rust
let mut qc = QuantumCircuit::new(2);
qc.h(0).cx(0, 1); // Bell state (|00> + |11>) / sqrt(2)

// Run 1024 measurement shots
let result = qc.simulate(1024);

// Print state amplitudes, probabilities, and measurement counts
println!("{}", result.to_display_string());
```

**Output:**
```text
=== Quantum Statevector Simulation (2 Qubits) ===

State Amplitudes & Probabilities:
|00> : 0.707107 + 0.000000i  (Prob: 50.0000%)
|11> : 0.707107 + 0.000000i  (Prob: 50.0000%)

Measurement Sampling (1024 Shots):
{
  "00": 512  (50.00%)
  "11": 512  (50.00%)
}
```

### Engine 2: Density Matrix Simulation & Partial Trace (`simulate_dm`)

Use `.simulate_dm(trace_qubit)` for mixed-state representation ($\rho = |\psi\rangle\langle\psi|$) and subsystem entanglement probing.

- **`trace_qubit = None`**: Returns the full $2^n \times 2^n$ density matrix $\rho$.
- **`trace_qubit = Some(q)`**: Computes the partial trace $\rho_A = \mathrm{Tr}_B(\rho)$, integrating out qubit $q$ to inspect subsystem decoherence and entanglement entropy.

```rust
let mut qc = QuantumCircuit::new(2);
qc.h(0).cx(0, 1); // Entangled Bell state

// Perform partial trace, tracing out qubit 1
let dm_result = qc.simulate_dm(Some(1));

// Print reduced density matrix
println!("{}", dm_result.to_display_string());
```

**Output:**
```text
=== Density Matrix Simulation (1 Qubits, 2x2 Matrix) ===
Partial trace applied to qubit q1.

Density Matrix (Real + Imaginary):
0.5000+0.0000i  0.0000+0.0000i  
0.0000+0.0000i  0.5000+0.0000i  
```
*(Tracing out one qubit of a Bell pair leaves the remaining qubit in a maximally mixed state $\rho = \frac{1}{2}I$, proving maximal entanglement!)*

---

## 4. Measurement & Sampling

You can explicitly attach measurement operations to map quantum state results into classical bit registers:

```rust
let mut qc = QuantumCircuit::with_cbits(2, 2);
qc.h(0)
  .cx(0, 1);

// Measure qubit 0 into classical bit 0, and qubit 1 into classical bit 1
qc.measure(0, 0);
qc.measure(1, 1);

// Or measure all qubits automatically:
// qc.measure_all();
```

---

## 5. Circuit Optimization Pass Manager

The simulator includes an automated pass manager that eliminates redundant operations (e.g., self-inverses $H H = I$, $X X = I$, $S S^\dagger = I$, $T T^\dagger = I$) and merges continuous rotation gates ($R_z(\alpha) R_z(\beta) \to R_z(\alpha+\beta)$).

```rust
let mut qc = QuantumCircuit::new(1);
qc.h(0).h(0); // Self-cancelling Hadamard pair

// Optimize the circuit
let opt_qc = qc.optimize();

// Drawn diagram will show an empty circuit (cancelled to Identity!)
opt_qc.draw();
```

---

## 6. JSON Circuit Input, Serialization & Export Formats

### A. Programmatic JSON Import & Export
You can easily import and export quantum circuits to and from JSON format:

```rust
use quantum_sim::circuit::quantum_circuit::QuantumCircuit;

// 1. Export circuit to JSON string
let mut qc = QuantumCircuit::new(2);
qc.h(0).cx(0, 1);
let json_str = qc.to_json();

// 2. Load circuit from JSON string
let loaded_qc = QuantumCircuit::from_json(&json_str).expect("Valid JSON circuit");

// 3. Load circuit directly from a JSON file
let file_qc = QuantumCircuit::from_json_file("path/to/circuit.json").expect("File exists");

// 4. Simulate or visualize
let res = file_qc.simulate(1024);
file_qc.draw();
```

---

### B. Standard Quantum Circuit JSON Schema

The Rust Quantum Simulator accepts JSON circuit definitions in the standard **Circuit DTO** schema (as well as native IR JSON serialization).

#### Root Object Schema
| Field | Type | Required | Description |
|---|---|---|---|
| `version` | `integer` | Optional (default: `1`) | Schema version (1) |
| `num_qubits` | `integer` | **Required** | Total number of quantum qubits in the circuit |
| `ops` | `array` | **Required** | Ordered list of gate and measurement operations |

#### Operation Object (`ops[...]`) Schema & Aliases
| Field | Type | Aliases | Description |
|---|---|---|---|
| `op` | `string` | - | Case-insensitive gate name (e.g., `"h"`, `"cx"`, `"rz"`, `"measure"`) |
| `targets` | `array[int]` | `target`, `qubit`, `qubits` | Target qubit index or indices |
| `controls` | `array[int]` | `control` | Control qubit index or indices for controlled gates |
| `params` | `array[float]` | `param`, `theta`, `angle` | Rotation angle(s) $\theta$ in radians for parameterized gates |
| `cbit` | `integer` | - | Classical bit index for measurement (defaults to qubit index if omitted) |

#### Supported Gates Taxonomy in JSON
| Category | Gate Names / Aliases | Target(s) | Control(s) | Param(s) | Example JSON |
|---|---|---|---|---|---|
| **Single-Qubit** | `h`, `x`, `y`, `z`, `s`, `t`, `i`/`id` | 1 | 0 | 0 | `{ "op": "h", "targets": [0] }` |
| **Rotations** | `rx`, `ry`, `rz` | 1 | 0 | 1 ($\theta$) | `{ "op": "rz", "target": 0, "theta": 1.570796 }` |
| **Two-Qubit** | `cx`/`cnot`, `cz` | 1 | 1 | 0 | `{ "op": "cx", "control": 0, "target": 1 }` |
| **Swap** | `swap` | 2 | 0 | 0 | `{ "op": "swap", "targets": [0, 1] }` |
| **Controlled-Swap**| `cswap`/`fredkin` | 2 | 1 | 0 | `{ "op": "cswap", "control": 0, "targets": [1, 2] }` |
| **Measurement** | `measure` | 1 (`qubit`) | 0 | 0 | `{ "op": "measure", "qubit": 0, "cbit": 0 }` |

---

### C. Sample JSON Circuit Files

#### Sample 1: 3-Qubit GHZ Entanglement State (`ghz_circuit.json`)
```json
{
  "version": 1,
  "num_qubits": 3,
  "ops": [
    { "op": "h", "targets": [0] },
    { "op": "cx", "controls": [0], "targets": [1] },
    { "op": "cx", "controls": [1], "targets": [2] },
    { "op": "measure", "qubit": 0, "cbit": 0 },
    { "op": "measure", "qubit": 1, "cbit": 1 },
    { "op": "measure", "qubit": 2, "cbit": 2 }
  ]
}
```

#### Sample 2: Parameterized Rotation Circuit (`rotations.json`)
```json
{
  "version": 1,
  "num_qubits": 2,
  "ops": [
    { "op": "h", "target": 0 },
    { "op": "rx", "target": 0, "theta": 1.5707963267948966 },
    { "op": "ry", "target": 1, "theta": 3.141592653589793 },
    { "op": "cx", "control": 0, "target": 1 },
    { "op": "rz", "target": 1, "theta": 0.7853981633974483 },
    { "op": "measure", "qubit": 0, "cbit": 0 },
    { "op": "measure", "qubit": 1, "cbit": 1 }
  ]
}
```

---

### D. Executing JSON Circuits via CLI

You can execute JSON circuit files directly from the command line without writing any Rust code:

```bash
# 1. Statevector simulation with 1000 measurement shots
cargo run -- circuit.json --shots 1000

# 2. Output ASCII circuit diagram
cargo run -- circuit.json --out ascii

# 3. Density Matrix evolution with optional partial trace
cargo run -- circuit.json --out dm --trace 1

# 4. Transpile and export to OpenQASM 3.0 / 2.0
cargo run -- circuit.json --out qasm3
cargo run -- circuit.json --out qasm2

# 5. Output raw simulation results formatted as JSON
cargo run -- circuit.json --shots 1024 --json

# 6. Execute JSON string directly from CLI
cargo run -- --json-str '{"num_qubits": 2, "ops": [{"op": "h", "target": 0}, {"op": "cx", "control": 0, "target": 1}]}'
```

---

### E. Interactive Menu (Option 3)

Launch the interactive simulator:
```bash
cargo run
```
Select **Option 3**:
```text
Choose any one of the following options:

1. To build an arbitrary circuit
2. To run a Rust implementation
3. To load and execute a circuit from JSON

Enter your choice: 3
Enter JSON file path or JSON string: circuit.json
```

---

### F. Exporting & Visualization Formats

The simulator supports multiple export targets for presentation, debugging, and cross-framework hardware execution:

```rust
let mut qc = QuantumCircuit::new(2);
qc.h(0).cx(0, 1);

// 1. ASCII Circuit Diagram
println!("{}", qc.to_ascii());
qc.draw();

// 2. OpenQASM 2.0 Export
let qasm2_str = qc.to_qasm2();

// 3. OpenQASM 3.0 Export
let qasm3_str = qc.to_qasm3();

// 4. JSON Serialization
let json_str = qc.to_json();
```

---

## 7. Using in Jupyter Notebooks (Evcxr Kernel)

You can run the simulator interactively in Jupyter notebooks using the Evcxr Rust Kernel.

Place your notebook inside the `exercises/` folder and include the local path dependency:

```rust
:dep quantum_sim = { path = ".." }

use quantum_sim::QuantumCircuit;

let mut qc = QuantumCircuit::new(2);
qc.h(0).cx(0, 1);
qc.draw();
```

---

## 8. Practical Lab Examples

### Example A: Bell State Preparation & Entanglement (Beginner Lab)

```rust
use quantum_sim::QuantumCircuit;

fn main() {
    // Prepare Bell State: (|00> + |11>) / sqrt(2)
    let mut qc = QuantumCircuit::new(2);
    qc.h(0)
      .cx(0, 1);

    qc.draw();
    
    let res = qc.simulate(1000);
    println!("{}", res.to_display_string());
}
```

### Example B: Quantum Teleportation (Advanced Lab)

```rust
use quantum_sim::QuantumCircuit;

fn main() {
    // Qubit 0: State to teleport (|1>)
    // Qubit 1: Alice's entangled qubit
    // Qubit 2: Bob's target qubit
    let mut qc = QuantumCircuit::new(3);

    // Initialize qubit 0 to |1> using X
    qc.x(0);

    // Step 1: Create Bell pair between Alice (q1) and Bob (q2)
    qc.h(1).cx(1, 2);

    // Step 2: Alice applies Bell measurement on (q0, q1)
    qc.cx(0, 1).h(0);

    // Step 3: Bob applies classical corrections
    qc.cx(1, 2).cz(0, 2);

    // Verify state: Qubit 2 now holds Alice's initial state (|1>)!
    let res = qc.simulate(0);
    println!("{}", res.to_display_string());
}
```

### Example C: Grover Search (2-Qubit Oracle Lab)

```rust
use quantum_sim::QuantumCircuit;

fn main() {
    // Search for target state |11> using Grover's Algorithm
    let mut qc = QuantumCircuit::new(2);

    // 1. Equal superposition
    qc.h(0).h(1);

    // 2. Oracle for |11> (Controlled-Z)
    qc.cz(0, 1);

    // 3. Diffusion Operator (Amplifier)
    qc.h(0).h(1)
      .x(0).x(1)
      .cz(0, 1)
      .x(0).x(1)
      .h(0).h(1);

    // Simulate 1000 shots: State |11> will be measured with ~100% probability!
    let res = qc.simulate(1000);
    println!("{}", res.to_display_string());
}
```

---

# Compiler Optimization Passes & Ablation Architecture

QSRust incorporates an Ahead-of-Time (AOT) circuit optimizer and peephole pass-manager located in [`src/pass_manager/passmanager.rs`](file:///e:/Simulator/QSRust/Quantum-Simulator-using-RUST-main/src/pass_manager/passmanager.rs). The pass manager operates directly on High-Level Intermediate Representation (HIR) nodes with $O(N)$ linear-scan complexity.

### Modular Pass Functions Available:
1. **Self-Inverse Cancellation (`pass_self_inverse`)**:
   - Eliminates consecutive identical self-inverse single-qubit gates on the same target:
     $$H \cdot H = I, \quad X \cdot X = I, \quad Z \cdot Z = I$$
   - Yields typical gate reductions of **$57\%\text{--}58\%$** on unoptimized circuits.
2. **Continuous Rotation Angle Fusion (`pass_rotation_fusion`)**:
   - Fuses adjacent single-qubit rotation gates along identical axes:
     $$R_x(a) \cdot R_x(b) = R_x(a+b), \quad R_y(a) \cdot R_y(b) = R_y(a+b), \quad R_z(a) \cdot R_z(b) = R_z(a+b)$$
   - Angles are normalized to $[-\pi, \pi)$. If $|a+b| < 10^{-12}$, the gate is completely cancelled.
3. **Zero-Angle Rotation Pruning (`pass_zero_angle_pruning`)**:
   - Prunes rotation operations where parameter $\theta \approx 0$ ($|\theta| < 10^{-12}$).
4. **Full Multi-Pass Pipeline (`passmanager`)**:
   - Combines self-inverse cancellation, continuous rotation fusion, and zero-angle pruning into a unified optimization pass.

---

# Multi-Threaded Gate Optimizations & Rayon Parallel Kernels

All single-qubit, two-qubit, and multi-qubit entangling gates in QSRust utilize **Rayon** dynamic work-stealing parallelism:
- **Parallel Chunking**: Unitary amplitude loops partition the $2^N$ statevector into cache-aligned chunks (`PARALLEL_THRESHOLD = 4096`).
- **Parallel SWAP Implementation**: [`src/gates/swap/swap.rs`](file:///e:/Simulator/QSRust/Quantum-Simulator-using-RUST-main/src/gates/swap/swap.rs) uses a parallel gather iterator to swap amplitude pairs across stride boundaries concurrently without lock contention.
- **Zero-Allocation Out-of-Place Execution**: A dedicated reusable scratch buffer eliminates heap allocations during gate sequences.

---

# Scientific Benchmark & Telemetry CLI (`qsrust_benchmark`)

QSRust includes a dedicated, standalone benchmarking CLI binary in [`src/bin/qsrust_benchmark.rs`](file:///e:/Simulator/QSRust/Quantum-Simulator-using-RUST-main/src/bin/qsrust_benchmark.rs) designed for rigorous comparative analysis conforming to *Elsevier Simulation Modelling Practice and Theory* (SIMPAT) standards.

### Compilation:
```bash
cargo build --release --bin qsrust_benchmark
```

### Options & Usage:
```bash
# Run all benchmark circuits across 10 to 24 qubits
./target/release/qsrust_benchmark --circuit all --qubits 10,12,14,16,18,20,22,24 --repeats 5

# Benchmark a custom JSON circuit in Statevector mode
./target/release/qsrust_benchmark --circuit test_circuit.json --repeats 5

# Benchmark a custom JSON circuit in Density Matrix mode with JSON metrics output
./target/release/qsrust_benchmark --representation dm --circuit test_circuit.json --repeats 5 --json

# Run fine-grained compiler pass-manager ablation study
./target/release/qsrust_benchmark --circuit ablation --qubits 10,14,18,20 --repeats 5 --json

# Run thread scaling sweep on N=20 qubits
./target/release/qsrust_benchmark --circuit qft --qubits 20 --threads 1,2,4,8,16 --repeats 5
```

### Metrics Reported:
- **Execution Latency**: Sample Mean ($\mu$), Standard Deviation ($\sigma$), Min, and Max over $R$ statistical repetitions.
- **Gate Throughput**: Millions of Operations per Second ($\text{Mops/s}$).
- **Effective Memory Bandwidth**: Streamed array throughput ($\text{GB/s}$).
- **Theoretical Statevector Memory**: Double-precision memory requirement ($2^N \times 16\text{ bytes}$).
- **Empirical Peak Process Memory**: Process Peak Resident Set Size ($\text{RSS}$) measured via OS kernel performance counters.

---

# Quantum Noise Modeling & Simulation

QSRust provides a full-featured, mathematically rigorous quantum noise modeling suite supporting both **Master Equation Density Matrix Simulation** (deterministic Kraus channel evolution) and **Monte Carlo Quantum Trajectory Statevector Simulation** (stochastic wave-function collapse).

```
                      ┌───────────────────────────────┐
                      │    Quantum Circuit + Noise    │
                      └──────────────┬────────────────┘
                                     │
                 ┌───────────────────┴───────────────────┐
                 ▼                                       ▼
    ┌─────────────────────────┐             ┌─────────────────────────┐
    │  Density Matrix Engine  │             │   StateVector Engine    │
    │  (Master Equation Kraus)│             │ (Monte Carlo Trajectory)│
    │  ρ' = ∑ K_k ρ K_k†     │             │ |ψ'⟩ = K_k|ψ⟩ / √p_k    │
    └────────────┬────────────┘             └────────────┬────────────┘
                 │                                       │
                 ▼                                       ▼
        Exact Mixed State                    Empirical Shot Counts &
      Reduced Density Matrix                   Probability Sampling
```

## 1. Supported Quantum Noise Channels

| Noise Model | Mathematical Representation | Physical Interpretation |
| :--- | :--- | :--- |
| **1-Qubit Depolarizing** | $\mathcal{E}(\rho) = (1-p)\rho + \frac{p}{3}(X\rho X + Y\rho Y + Z\rho Z)$ | Isotropic decoherence across all Bloch sphere axes |
| **2-Qubit Depolarizing** | $\mathcal{E}(\rho) = (1-p)\rho + \frac{p}{15}\sum_{P_i \otimes P_j \ne I \otimes I} (P_i \otimes P_j)\rho(P_i \otimes P_j)^\dagger$ | Two-qubit entangling gate crosstalk & fidelity loss |
| **Amplitude Damping ($T_1$)** | $K_0 = \begin{pmatrix} 1 & 0 \\ 0 & \sqrt{1-\gamma} \end{pmatrix}, \quad K_1 = \begin{pmatrix} 0 & \sqrt{\gamma} \\ 0 & 0 \end{pmatrix}$ | Energy dissipation & relaxation from $\|1\rangle \to \|0\rangle$ |
| **Phase Damping ($T_2$)** | $K_0 = \begin{pmatrix} 1 & 0 \\ 0 & \sqrt{1-\lambda} \end{pmatrix}, \quad K_1 = \begin{pmatrix} 0 & 0 \\ 0 & \sqrt{\lambda} \end{pmatrix}$ | Pure dephasing without energy loss (loss of quantum phase) |
| **Thermal Relaxation** | Composition of $T_1$ relaxation and $T_2$ dephasing over gate duration $\tau$ | Finite-temperature physical environment interaction |
| **Bit-Flip** | $\mathcal{E}(\rho) = (1-p)\rho + p X\rho X$ | Classical bit-flip error ($X$) |
| **Phase-Flip** | $\mathcal{E}(\rho) = (1-p)\rho + p Z\rho Z$ | Classical phase-flip error ($Z$) |
| **Generalized Pauli** | $\mathcal{E}(\rho) = (1-p_x-p_y-p_z)\rho + p_x X\rho X + p_y Y\rho Y + p_z Z\rho Z$ | Arbitrary asymmetric Pauli noise channel |
| **Readout / Measurement** | Classical transition matrix: $P(0\|1), P(1\|0)$ | Detector & measurement apparatus misclassification |
| **Custom Kraus Channels** | Arbitrary matrices $\{K_k\}$ satisfying $\sum_k K_k^\dagger K_k = I$ | Custom user-defined CPTP maps |

---

## 2. Programmatic Rust API

### Building and Simulating with Noise Models

```rust
use qurasp::QuantumCircuit;
use qurasp::noise::noise_model::NoiseModel;

fn main() {
    // 1. Build a 2-qubit Bell State circuit
    let mut qc = QuantumCircuit::new(2);
    qc.h(0).cx(0, 1);

    // 2. Define a Noise Model
    let mut noise = NoiseModel::new();
    noise
        .add_all_qubit_depolarizing(0.01)       // 1% 1-qubit gate error
        .add_all_qubit_depolarizing_2q(0.02)    // 2% 2-qubit gate error
        .add_readout_error(0.02, 0.02);         // 2% measurement error

    // 3A. Exact Master Equation Density Matrix Simulation
    let dm_result = qc.simulate_dm_noisy(&noise, None);
    println!("{}", dm_result.to_display_string());

    // 3B. Stochastic Monte Carlo Quantum Trajectory Sampling
    let sv_result = qc.simulate_noisy(&noise, 2048);
    println!("{}", sv_result.to_display_string());
}
```

### Simulating Thermal Relaxation & Damping ($T_1, T_2$)

```rust
use qurasp::QuantumCircuit;
use qurasp::noise::noise_model::NoiseModel;

let mut noise = NoiseModel::new();
// T1 = 50µs, T2 = 70µs, gate duration = 20ns
noise.add_all_qubit_thermal_relaxation(50e-6, 70e-6, 20e-9);

let mut qc = QuantumCircuit::new(1);
qc.x(0); // Prepare |1>

let res = qc.simulate_dm_noisy(&noise, None);
println!("{}", res.to_display_string());
```

---

## 3. CLI Simulation with Noise Flags

You can apply noise directly to any JSON circuit via command-line flags:

```bash
# 1. Simulate with 2% 1-qubit depolarizing noise on Density Matrix
cargo run -- circuit.json --out dm --noise depolarizing:0.02

# 2. Simulate with 5% Amplitude Damping (T1 energy decay)
cargo run -- circuit.json --out dm --noise amplitude_damping:0.05

# 3. Simulate with Phase Damping (T2 dephasing)
cargo run -- circuit.json --out dm --noise phase_damping:0.03

# 4. Simulate with Bit-Flip Noise on 1000 Monte Carlo shots
cargo run -- circuit.json --out sim --shots 1000 --noise bit_flip:0.05

# 5. Simulate with 3% Measurement Readout Error
cargo run -- circuit.json --out sim --shots 2048 --noise readout:0.03

# 6. Simulate using a full custom JSON noise model file
cargo run -- circuit.json --out sim --shots 5000 --noise-model my_noise_model.json --json
```

---

## 4. Noise Model JSON Schema

Noise models can be saved and loaded from standalone JSON files:

```json
{
  "all_1q": {
    "operators": [
      [
        {"re": 0.989949, "im": 0.0}, {"re": 0.0, "im": 0.0},
        {"re": 0.0, "im": 0.0}, {"re": 0.989949, "im": 0.0}
      ],
      [
        {"re": 0.0, "im": 0.0}, {"re": 0.081649, "im": 0.0},
        {"re": 0.081649, "im": 0.0}, {"re": 0.0, "im": 0.0}
      ],
      [
        {"re": 0.0, "im": 0.0}, {"re": 0.0, "im": -0.081649},
        {"re": 0.0, "im": 0.081649}, {"re": 0.0, "im": 0.0}
      ],
      [
        {"re": 0.081649, "im": 0.0}, {"re": 0.0, "im": 0.0},
        {"re": 0.0, "im": 0.0}, {"re": -0.081649, "im": 0.0}
      ]
    ],
    "probabilities": [0.98, 0.006666, 0.006666, 0.006666]
  },
  "default_readout": {
    "p0_given_1": 0.02,
    "p1_given_0": 0.01
  },
  "readout_errors": {
    "0": {
      "p0_given_1": 0.03,
      "p1_given_0": 0.015
    }
  }
}
```

Load in Rust via:
```rust
let noise = NoiseModel::from_json_file("my_noise_model.json")?;
let result = qc.simulate_noisy(&noise, 1024);
```

---

# 🎓 Interactive Quantum Computing Laboratory Curriculum (Rust & Jupyter)

QuRASP includes an interactive laboratory curriculum implemented in Jupyter Notebooks powered by the Rust **Evcxr** interactive engine.

```text
=================================================================================================
                                     QuRASP LABS ROADMAP
=================================================================================================
  MODULE 1: Foundations & Density Matrices (exercises/01_foundations_beginner.ipynb)
  ├── Lab 01: Statevectors, Superposition & Born Rule Measurement Statistics (O(1/√N) shot noise)
  ├── Lab 02: Unitary Dynamics, Relative Phase, Pauli Gates & Parameterized Bloch Rotations Ry(θ)
  ├── Lab 03: Multi-Qubit Systems, Entangling CX/CZ Gates & 4 Maximally Entangled Bell States
  └── Lab 04: Density Operator Formalism ρ, Pure vs Mixed States, Purity Tr(ρ²), and Partial Trace

  MODULE 2: Quantum Algorithms & Circuit Compilation (exercises/02_quantum_information_intermediate.ipynb)
  ├── Lab 05: Quantum Interference, Phase Kickback & Complete Deutsch-Jozsa Algorithm (O(1))
  ├── Lab 06: Quantum Search & Amplitude Amplification: Grover's 2-Qubit Algorithm (100% Success)
  ├── Lab 07: Non-Local Information Processing: Quantum Teleportation & Superdense Coding
  └── Lab 08: Compiler Optimization Pass Manager: Gate Fusion, Rotation Merging & Identity Cancellation

  MODULE 3: NISQ Noise, Quantum Error Mitigation & Active QEC (exercises/03_advanced_quantum_experiments.ipynb)
  ├── Lab 09: Open Quantum Systems & Master Equation Density Matrix Simulation under CPTP Kraus Channels
  ├── Lab 10: Environmental Decoherence: T1 Energy Relaxation & T2 Pure Dephasing Phase Damping
  ├── Lab 11: Quantum Error Mitigation (QEM): Readout Inversion (M⁻¹) & Zero-Noise Extrapolation (ZNE)
  ├── Lab 12: Active Quantum Error Correction: 3-Qubit Bit-Flip Repetition Code with Parity Stabilizers
  └── Lab 13: Capstone Co-Design Benchmark: Grover Search vs Teleportation under Composite Hardware Noise
=================================================================================================
```

---

## 🛠️ System Configuration & Setup Guide (Cross-Platform)

QuRASP exercises run natively and identically across **Windows**, **macOS** (Apple Silicon M1/M2/M3/M4 & Intel), **Linux**, and **Docker / Dev Containers**.

### 1. Prerequisites
- **Rust Toolchain** (1.80+ recommended): [Install via rustup](https://rustup.rs/)
- **Jupyter Environment**: Either **VS Code** (with the official *Jupyter* extension) OR **JupyterLab** (`pip install jupyterlab`).

### 2. Install the Rust Jupyter Kernel (One-Time Setup)
Install `evcxr_jupyter` using Cargo and register the kernel with your local Jupyter runtime:

#### On Windows (PowerShell):
```powershell
cargo install evcxr_jupyter
& "$env:USERPROFILE\.cargo\bin\evcxr_jupyter.exe" --install
```

#### On macOS / Linux (Terminal):
```bash
cargo install evcxr_jupyter
evcxr_jupyter --install
```

*(This automatically writes the `rust` kernel specification into `%APPDATA%\jupyter\kernels\rust` on Windows, `~/.local/share/jupyter/kernels/rust` on Linux, and `~/Library/Jupyter/kernels/rust` on macOS).*

---

## 🚀 Running the Exercises Smoothly

### Option A: Running in Visual Studio Code (Recommended)
1. Open this repository folder in VS Code.
2. If VS Code was already open before installing the kernel, reload the window once:
   - Press <kbd>Ctrl</kbd>+<kbd>Shift</kbd>+<kbd>P</kbd> (or <kbd>Cmd</kbd>+<kbd>Shift</kbd>+<kbd>P</kbd> on macOS).
   - Select **`Developer: Reload Window`**.
3. Open any exercise notebook from the `exercises/` folder:
   - [`exercises/01_foundations_beginner.ipynb`](exercises/01_foundations_beginner.ipynb)
   - [`exercises/02_quantum_information_intermediate.ipynb`](exercises/02_quantum_information_intermediate.ipynb)
   - [`exercises/03_advanced_quantum_experiments.ipynb`](exercises/03_advanced_quantum_experiments.ipynb)
4. Click **Select Kernel** at the top-right corner $\rightarrow$ **Jupyter Kernel...** $\rightarrow$ select **Rust**.
5. Execute cells using <kbd>Shift</kbd> + <kbd>Enter</kbd>.

### Option B: Running in JupyterLab / Classic Jupyter Notebook
1. Start JupyterLab from the repository root:
   ```bash
   jupyter lab
   ```
2. Navigate into the `exercises/` folder and open any notebook. The kernel will automatically connect to `Rust`.

---

## ⚡ Performance Tips & Troubleshooting

### 1. Initial Compilation Latency (Cold Start)
- When executing the setup cell (`:dep qurasp = { path = ".." }`), Evcxr invokes `cargo` to compile `qurasp` and its dependency graph into a dynamic shared library.
- On Windows, macOS, and Linux, this initial compilation takes **~15–25 seconds** on cold start while the status spinner rotates.
- **Subsequent cell runs**: Once the library is compiled in memory, all circuit creations, state evolutions, gate sweeps, and simulations execute in **milliseconds** (< 0.7s).

### 2. VS Code "No Kernel / Connecting" Indicator
- If VS Code does not immediately list the Rust kernel:
  1. Verify the kernel is installed: `python -c "import jupyter_client; print(jupyter_client.kernelspec.find_kernel_specs())"` (should list `'rust'`).
  2. Reload VS Code: `Ctrl+Shift+P` $\rightarrow$ `Developer: Reload Window`.
  3. Ensure `jupyter` and `jupyter_client` are installed in your active Python environment.

### 3. Clean Recompilation after Source Code Edits
- If you modify Rust engine source files in `src/`, restart the notebook kernel (<kbd>Restart Kernel</kbd> in VS Code / Jupyter) and run Cell 1 to re-link against the updated crate.




