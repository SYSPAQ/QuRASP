use crate::cpu::backend::backend::Backend;
use crate::cpu::backend::quantum_backend::QuantumBackend;
use crate::cpu::density_matrix::density_matrix::DensityMatrix;
use crate::cpu::state_vector::statevector::{StateVector, MAX_DENSE_QUBITS};
use crate::fusion::{self, CostModel, Fused, OpInfo};
use crate::ir::hir::{GateKind, HirGate, HirOp};
use crate::noise::noise_model::NoiseModel;
use crate::pass_manager::passmanager::{gate_to_matrix_1q, gate_to_matrix_2q};
use num_complex::Complex;

pub const FUSION_ENV: &str = "QURASP_CPU_FUSION";

pub const FUSION_MIN_QUBITS: usize = 14;

pub const COSTS_ENV: &str = "QURASP_CPU_FUSION_COSTS";

pub fn cpu_cost_model() -> CostModel {
    if let Ok(v) = std::env::var(COSTS_ENV) {
        let tenths: Vec<u32> = v.split(',').filter_map(|x| x.trim().parse().ok()).collect();
        if (1..=MAX_DENSE_QUBITS).contains(&tenths.len()) && tenths.iter().all(|&t| t > 0) {
            return CostModel { tenths };
        }
        eprintln!("warning: ignoring {COSTS_ENV}={v:?} (expected 1 to {MAX_DENSE_QUBITS} positive numbers)");
    }
    CostModel { tenths: vec![10, 11, 12, 14, 22] }
}

fn fusion_enabled(n: usize) -> bool {
    n >= FUSION_MIN_QUBITS && std::env::var(FUSION_ENV).map_or(true, |v| v != "0")
}

pub fn evolve_statevector(n: usize, ops: &[HirOp]) -> StateVector {
    let mut backend = Backend::new(StateVector::new_zero(n));
    if fusion_enabled(n) {
        for f in fuse_gates(n, ops) {
            match f {
                Fused::Op(g) => backend.execute_gate(&g),
                Fused::Block { qubits, u } => backend.state.apply_dense(&qubits, &u),
            }
        }
        return backend.state;
    }
    for op in ops {
        if let HirOp::Gate(g) = op {
            backend.execute_gate(g);
        }
    }
    backend.state
}

pub fn fuse_gates(n: usize, ops: &[HirOp]) -> Vec<Fused<HirGate>> {
    let mut wire: Vec<usize> = (0..n).collect();
    let mut gates = Vec::with_capacity(ops.len());
    for op in ops {
        let HirOp::Gate(g) = op else { continue };
        if g.kind == GateKind::I {
            continue;
        }
        if g.kind == GateKind::SWAP && g.controls.is_empty() {
            wire.swap(g.targets[0], g.targets[1]);
            continue;
        }
        let mut g = g.clone();
        g.targets.iter_mut().for_each(|q| *q = wire[*q]);
        g.controls.iter_mut().for_each(|q| *q = wire[*q]);
        gates.push(g);
    }
    let model = cpu_cost_model();
    let mut out = fusion::fuse(&gates, &model, false, |g| gate_info(g, &model));

    for q in 0..n {
        let w = wire[q];
        if w != q {
            let r = wire.iter().position(|&x| x == q).unwrap();
            out.push(Fused::Op(HirGate { kind: GateKind::SWAP, targets: vec![q, w], controls: vec![], params: vec![] }));
            wire[r] = w;
            wire[q] = q;
        }
    }
    out
}

fn gate_info(g: &HirGate, model: &CostModel) -> OpInfo {
    let mut qubits = g.targets.clone();
    qubits.extend_from_slice(&g.controls);
    let u = if qubits.len() > MAX_DENSE_QUBITS.min(model.max_width()) {
        None
    } else {
        gate_matrix(g).map(|u| fusion::controlled_dense(&g.targets, &g.controls, &u).1)
    };
    OpInfo { qubits, u, cost: model.cost(1) }
}

fn gate_matrix(g: &HirGate) -> Option<Vec<Complex<f64>>> {
    let x = [Complex::new(0., 0.), Complex::new(1., 0.), Complex::new(1., 0.), Complex::new(0., 0.)];
    let z = [Complex::new(1., 0.), Complex::new(0., 0.), Complex::new(0., 0.), Complex::new(-1., 0.)];
    match g.kind {
        GateKind::CX => Some(x.to_vec()),
        GateKind::CZ => Some(z.to_vec()),
        GateKind::SWAP | GateKind::CSWAP => {
            let (a, b) = (g.targets[0], g.targets[1]);
            gate_to_matrix_2q(GateKind::SWAP, &[], &[], &[], a, b).map(|m| m.to_vec())
        }
        GateKind::Unitary2Q => {
            let (a, b) = (g.targets[0], g.targets[1]);
            gate_to_matrix_2q(GateKind::Unitary2Q, &[], &[], &g.params, a, b).map(|m| m.to_vec())
        }
        kind => gate_to_matrix_1q(kind, &g.params).map(|m| m.to_vec()),
    }
}

pub fn evolve_density_matrix(n: usize, ops: &[HirOp], noise: Option<&NoiseModel>) -> DensityMatrix {
    let mut backend = Backend::new(DensityMatrix::new_zero(n));
    for op in ops {
        match op {
            HirOp::Gate(g) => {
                backend.execute_gate(g);
                if let Some(nm) = noise {
                    backend.state.apply_noise_ops(&nm.noise_after(g));
                }
            }
            HirOp::Measure(m) => backend.state.measure_nonselective(m.qubit as usize),
        }
    }
    backend.state
}
