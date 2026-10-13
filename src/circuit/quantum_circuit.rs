use crate::backends::{
    DensityMatrixSimResult, StateVectorSimResult, emit_ascii, emit_qasm2, emit_qasm3,
    simulate_density_matrix, simulate_density_matrix_noisy, simulate_statevector,
    simulate_statevector_noisy,
};
use crate::frontend::dto::{CircuitDTO, dto_to_ast, parse_json};
use crate::frontend::lower::lower_hir_to_ir;
use crate::frontend::opt::optimize_ir;
use crate::frontend::validate::validate_ast;
use crate::ir::hir::{GateKind, HirCircuit, HirGate, HirMeasure, HirOp};
use crate::ir::ir::{IR, IROp};
use crate::noise::noise_model::NoiseModel;
use std::path::Path;

/// A fluent, high-level Quantum Circuit builder and runner for Rust applications.
#[derive(Debug, Clone)]
pub struct QuantumCircuit {
    pub num_qubits: u32,
    pub num_cbits: u32,
    pub ops: Vec<HirOp>,
}

impl QuantumCircuit {
    /// Create a new quantum circuit with the specified number of qubits.
    pub fn new(num_qubits: u32) -> Self {
        Self {
            num_qubits,
            num_cbits: 0,
            ops: Vec::new(),
        }
    }

    /// Create a new quantum circuit with qubits and classical bits.
    pub fn with_cbits(num_qubits: u32, num_cbits: u32) -> Self {
        Self {
            num_qubits,
            num_cbits,
            ops: Vec::new(),
        }
    }

    // -------------------------------------------------------------
    // Single-Qubit Gates
    // -------------------------------------------------------------

    pub fn h(&mut self, target: usize) -> &mut Self {
        self.ops.push(HirCircuit::hir_rep(
            GateKind::H,
            vec![target],
            vec![],
            vec![],
        ));
        self
    }

    pub fn x(&mut self, target: usize) -> &mut Self {
        self.ops.push(HirCircuit::hir_rep(
            GateKind::X,
            vec![target],
            vec![],
            vec![],
        ));
        self
    }

    pub fn y(&mut self, target: usize) -> &mut Self {
        self.ops.push(HirCircuit::hir_rep(
            GateKind::Y,
            vec![target],
            vec![],
            vec![],
        ));
        self
    }

    pub fn z(&mut self, target: usize) -> &mut Self {
        self.ops.push(HirCircuit::hir_rep(
            GateKind::Z,
            vec![target],
            vec![],
            vec![],
        ));
        self
    }

    pub fn s(&mut self, target: usize) -> &mut Self {
        self.ops.push(HirCircuit::hir_rep(
            GateKind::S,
            vec![target],
            vec![],
            vec![],
        ));
        self
    }

    pub fn t(&mut self, target: usize) -> &mut Self {
        self.ops.push(HirCircuit::hir_rep(
            GateKind::T,
            vec![target],
            vec![],
            vec![],
        ));
        self
    }

    pub fn i(&mut self, target: usize) -> &mut Self {
        self.ops.push(HirCircuit::hir_rep(
            GateKind::I,
            vec![target],
            vec![],
            vec![],
        ));
        self
    }

    // -------------------------------------------------------------
    // Parameterized Rotations
    // -------------------------------------------------------------

    pub fn rx(&mut self, target: usize, theta: f64) -> &mut Self {
        self.ops.push(HirCircuit::hir_rep(
            GateKind::RX,
            vec![target],
            vec![],
            vec![theta],
        ));
        self
    }

    pub fn ry(&mut self, target: usize, theta: f64) -> &mut Self {
        self.ops.push(HirCircuit::hir_rep(
            GateKind::RY,
            vec![target],
            vec![],
            vec![theta],
        ));
        self
    }

    pub fn rz(&mut self, target: usize, theta: f64) -> &mut Self {
        self.ops.push(HirCircuit::hir_rep(
            GateKind::RZ,
            vec![target],
            vec![],
            vec![theta],
        ));
        self
    }

    // -------------------------------------------------------------
    // Multi-Qubit Gates
    // -------------------------------------------------------------

    pub fn cx(&mut self, control: usize, target: usize) -> &mut Self {
        self.ops.push(HirCircuit::hir_rep(
            GateKind::CX,
            vec![target],
            vec![control],
            vec![],
        ));
        self
    }

    pub fn cnot(&mut self, control: usize, target: usize) -> &mut Self {
        self.cx(control, target)
    }

    pub fn cz(&mut self, control: usize, target: usize) -> &mut Self {
        self.ops.push(HirCircuit::hir_rep(
            GateKind::CZ,
            vec![target],
            vec![control],
            vec![],
        ));
        self
    }

    pub fn swap(&mut self, target1: usize, target2: usize) -> &mut Self {
        self.ops.push(HirCircuit::hir_rep(
            GateKind::SWAP,
            vec![target1, target2],
            vec![],
            vec![],
        ));
        self
    }

    pub fn cswap(&mut self, control: usize, target1: usize, target2: usize) -> &mut Self {
        self.ops.push(HirCircuit::hir_rep(
            GateKind::CSWAP,
            vec![target1, target2],
            vec![control],
            vec![],
        ));
        self
    }

    pub fn fredkin(&mut self, control: usize, target1: usize, target2: usize) -> &mut Self {
        self.cswap(control, target1, target2)
    }

    pub fn tdg(&mut self, target: usize) -> &mut Self {
        self.rz(target, -std::f64::consts::PI / 4.0)
    }

    pub fn ccx(&mut self, control1: usize, control2: usize, target: usize) -> &mut Self {
        self.h(target);
        self.cx(control2, target);
        self.rz(target, -std::f64::consts::PI / 4.0);
        self.cx(control1, target);
        self.t(target);
        self.cx(control2, target);
        self.rz(target, -std::f64::consts::PI / 4.0);
        self.cx(control1, target);
        self.t(control2);
        self.t(target);
        self.cx(control1, control2);
        self.h(target);
        self.t(control1);
        self.rz(control2, -std::f64::consts::PI / 4.0);
        self.cx(control1, control2);
        self
    }

    pub fn toffoli(&mut self, control1: usize, control2: usize, target: usize) -> &mut Self {
        self.ccx(control1, control2, target)
    }

    // -------------------------------------------------------------
    // Measurement Operations
    // -------------------------------------------------------------

    pub fn measure(&mut self, qubit: u32, cbit: u32) -> &mut Self {
        if cbit >= self.num_cbits {
            self.num_cbits = cbit + 1;
        }
        self.ops.push(HirOp::Measure(HirMeasure { qubit, cbit }));
        self
    }

    pub fn measure_all(&mut self) -> &mut Self {
        self.num_cbits = self.num_qubits;
        for q in 0..self.num_qubits {
            self.ops
                .push(HirOp::Measure(HirMeasure { qubit: q, cbit: q }));
        }
        self
    }

    // -------------------------------------------------------------
    // Output Emitters & Exporters
    // -------------------------------------------------------------

    /// Lower this circuit to the canonical Intermediate Representation (IR).

    pub fn to_ir(&self) -> IR {
        lower_hir_to_ir(HirCircuit {
            num_qubits: self.num_qubits,
            num_cbits: self.num_cbits,
            ops: self.ops.clone(),
        })
    }

    /// Generate an ASCII circuit diagram.
    pub fn to_ascii(&self) -> String {
        let ir = self.to_ir();
        emit_ascii(&ir)
    }

    /// Print the ASCII circuit diagram directly to standard output.
    pub fn draw(&self) {
        print!("{}", self.to_ascii());
    }

    /// Export the circuit to OpenQASM 3.0 format.
    pub fn to_qasm3(&self) -> String {
        let ir = self.to_ir();
        emit_qasm3(&ir)
    }

    /// Export the circuit to OpenQASM 2.0 format.
    pub fn to_qasm2(&self) -> String {
        let ir = self.to_ir();
        emit_qasm2(&ir)
    }

    /// Export the circuit definition to JSON format.
    pub fn to_json(&self) -> String {
        let ir = self.to_ir();
        serde_json::to_string_pretty(&ir).unwrap_or_default()
    }

    // -------------------------------------------------------------
    // Optimization & Simulation
    // -------------------------------------------------------------

    /// Optimize the circuit using inverse-cancellation and rotation-merging passes.
    pub fn optimize(&self) -> Self {
        let ir = self.to_ir();
        let opt_ir = optimize_ir(ir);
        Self::from_ir(&opt_ir)
    }

    /// Simulate statevector evolution and optionally sample measurement shots.
    pub fn simulate(&self, shots: usize) -> StateVectorSimResult {
        let ir = self.to_ir();
        simulate_statevector(&ir, shots)
    }

    /// Simulate statevector evolution under a noise model using Monte Carlo quantum trajectories.
    pub fn simulate_noisy(&self, noise: &NoiseModel, shots: usize) -> StateVectorSimResult {
        let ir = self.to_ir();
        simulate_statevector_noisy(&ir, shots, noise)
    }

    /// Simulate density matrix evolution with optional partial trace subsystem reduction.
    pub fn simulate_dm(&self, trace_qubit: Option<usize>) -> DensityMatrixSimResult {
        let ir = self.to_ir();
        simulate_density_matrix(&ir, trace_qubit)
    }

    /// Simulate density matrix evolution under a noise model using exact Kraus channel master equations.
    pub fn simulate_dm_noisy(
        &self,
        noise: &NoiseModel,
        trace_qubit: Option<usize>,
    ) -> DensityMatrixSimResult {
        let ir = self.to_ir();
        simulate_density_matrix_noisy(&ir, trace_qubit, noise)
    }

    /// Construct a QuantumCircuit from an IR object.
    pub fn from_ir(ir: &IR) -> Self {
        let ops = ir
            .ops
            .iter()
            .map(|op| match op {
                IROp::Gate {
                    kind,
                    targets,
                    controls,
                    params,
                } => HirOp::Gate(HirGate {
                    kind: *kind,
                    targets: targets.iter().map(|&t| t as usize).collect(),
                    controls: controls.iter().map(|&c| c as usize).collect(),
                    params: params.clone(),
                }),
                IROp::Measure { qubit, cbit } => HirOp::Measure(HirMeasure {
                    qubit: *qubit,
                    cbit: *cbit,
                }),
            })
            .collect();

        Self {
            num_qubits: ir.num_qubits,
            num_cbits: ir.num_cbits,
            ops,
        }
    }

    /// Construct a QuantumCircuit from a CircuitDTO object with full AST validation.
    pub fn from_dto(dto: CircuitDTO) -> Result<Self, String> {
        let ast = dto_to_ast(dto).map_err(|diags| {
            diags
                .iter()
                .map(|d| format!("[{}] {}: {}", d.code, d.path, d.message))
                .collect::<Vec<_>>()
                .join("\n")
        })?;
        let hir = validate_ast(ast).map_err(|diags| {
            diags
                .iter()
                .map(|d| format!("[{}] {}: {}", d.code, d.path, d.message))
                .collect::<Vec<_>>()
                .join("\n")
        })?;
        Ok(Self {
            num_qubits: hir.num_qubits,
            num_cbits: hir.num_cbits,
            ops: hir.ops,
        })
    }

    /// Load and construct a QuantumCircuit from a JSON string (supporting DTO and IR schemas).
    pub fn from_json(json_str: &str) -> Result<Self, String> {
        let trimmed = json_str.trim();
        // Try DTO format first
        if let Ok(dto) = parse_json(trimmed) {
            return Self::from_dto(dto);
        }
        // Try direct IR format
        if let Ok(ir) = serde_json::from_str::<IR>(trimmed) {
            return Ok(Self::from_ir(&ir));
        }
        // If neither parsed, return detailed error from DTO parser
        match parse_json(trimmed) {
            Ok(dto) => Self::from_dto(dto),
            Err(e) => Err(format!("Invalid quantum circuit JSON: {}", e)),
        }
    }

    /// Load and construct a QuantumCircuit from a JSON file path.
    pub fn from_json_file<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        let content = std::fs::read_to_string(path.as_ref()).map_err(|e| {
            format!(
                "Failed to read JSON circuit file '{}': {}",
                path.as_ref().display(),
                e
            )
        })?;
        Self::from_json(&content)
    }

    /// Automatically parse command-line flags (`--out <ascii|qasm3|qasm2|sim|dm|ir>`, `--shots <N>`, `--trace <Q>`, `--noise <spec>`, `--noise-model <file>`, `--json`, `--no-opt`) and output accordingly.
    pub fn run_cli(&self) {
        let mut out_fmt = "sim";
        let mut shots = 1024;
        let mut trace_qubit: Option<usize> = None;
        let mut json_out = false;
        let mut optimize = true;
        let mut noise_model: Option<NoiseModel> = None;

        let mut args = std::env::args().skip(1);
        while let Some(a) = args.next() {
            match a.as_str() {
                "--out" => {
                    let v = args.next().unwrap_or_default();
                    out_fmt = match v.to_lowercase().as_str() {
                        "ascii" => "ascii",
                        "qasm3" | "qasm" => "qasm3",
                        "qasm2" => "qasm2",
                        "dm" | "density" | "density_matrix" => "dm",
                        "ir" => "ir",
                        _ => "sim",
                    };
                }
                "--shots" => {
                    let s = args.next().unwrap_or_default();
                    shots = s.parse().unwrap_or(1024);
                }
                "--trace" => {
                    let s = args.next().unwrap_or_default();
                    trace_qubit = s.parse().ok();
                }
                "--noise-model" => {
                    let path = args.next().unwrap_or_default();
                    match NoiseModel::from_json_file(&path) {
                        Ok(nm) => noise_model = Some(nm),
                        Err(e) => eprintln!("Warning: Failed to load noise model: {}", e),
                    }
                }
                "--noise" => {
                    let spec = args.next().unwrap_or_default();
                    let parts: Vec<&str> = spec.split(':').collect();
                    let noise_type = parts.first().copied().unwrap_or_default().to_lowercase();
                    let param: f64 = parts.get(1).and_then(|p| p.parse().ok()).unwrap_or(0.01);

                    let mut nm = noise_model.unwrap_or_default();
                    match noise_type.as_str() {
                        "depolarizing" | "depol" => {
                            nm.add_all_qubit_depolarizing(param);
                            nm.add_all_qubit_depolarizing_2q(param * 2.0);
                        }
                        "bit_flip" | "bitflip" => {
                            nm.add_all_qubit_bit_flip(param);
                        }
                        "phase_flip" | "phaseflip" => {
                            nm.add_all_qubit_phase_flip(param);
                        }
                        "amplitude_damping" | "ad" | "t1" => {
                            nm.add_all_qubit_amplitude_damping(param);
                        }
                        "phase_damping" | "pd" | "t2" => {
                            nm.add_all_qubit_phase_damping(param);
                        }
                        "readout" | "measurement" => {
                            nm.add_readout_error(param, param);
                        }
                        _ => {
                            eprintln!("Warning: Unrecognized noise type '{}'", noise_type);
                        }
                    }
                    noise_model = Some(nm);
                }
                "--json" => {
                    json_out = true;
                }
                "--no-opt" => {
                    optimize = false;
                }
                _ => {}
            }
        }

        let circ = if optimize {
            self.optimize()
        } else {
            self.clone()
        };

        match out_fmt {
            "ascii" => {
                circ.draw();
            }
            "qasm3" => {
                println!("{}", circ.to_qasm3());
            }
            "qasm2" => {
                println!("{}", circ.to_qasm2());
            }
            "dm" => {
                let res = if let Some(ref nm) = noise_model {
                    circ.simulate_dm_noisy(nm, trace_qubit)
                } else {
                    circ.simulate_dm(trace_qubit)
                };
                if json_out {
                    println!("{}", serde_json::to_string_pretty(&res).unwrap());
                } else {
                    println!("{}", res.to_display_string());
                }
            }
            "ir" => {
                let ir = circ.to_ir();
                println!("{:#?}", ir);
            }
            _ => {
                let res = if let Some(ref nm) = noise_model {
                    circ.simulate_noisy(nm, shots)
                } else {
                    circ.simulate(shots)
                };
                if json_out {
                    println!("{}", serde_json::to_string_pretty(&res).unwrap());
                } else {
                    println!("{}", res.to_display_string());
                }
            }
        }
    }
}
