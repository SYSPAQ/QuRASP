use crate::backend::backend::Backend;
use crate::backend::quantum_backend::QuantumBackend;
use crate::density_matrix::density_matrix::DensityMatrix;
use crate::execution::execution::execute;
use crate::ir::hir::{GateKind, HirGate, HirMeasure, HirOp};
use crate::ir::ir::{IR, IROp};
use crate::measurement::measurement_sv::sample_counts;
use crate::noise::channel::{KrausChannel1Q, KrausChannel2Q};
use crate::noise::noise_model::NoiseModel;
use crate::pass_manager::passmanager::passmanager;
use crate::representation::index_to_bin;
use crate::state_vector::statevector::StateVector;
use num_complex::Complex;
use rand::Rng;
use rayon::prelude::*;
use serde::Serialize;
use std::collections::{BTreeMap, HashMap};

#[derive(Debug, Clone, Serialize)]
pub struct AmplitudeEntry {
    pub state: String,
    pub index: usize,
    pub real: f64,
    pub imag: f64,
    pub probability: f64,
}

#[derive(Debug, Clone, Serialize)]
pub struct StateVectorSimResult {
    pub num_qubits: usize,
    pub amplitudes: Vec<AmplitudeEntry>,
    pub counts: Option<BTreeMap<String, usize>>,
    pub shots: usize,
}

#[derive(Debug, Clone, Serialize)]
pub struct DensityMatrixSimResult {
    pub num_qubits: usize,
    pub dimension: usize,
    pub traced_qubit: Option<usize>,
    pub matrix_real: Vec<Vec<f64>>,
    pub matrix_imag: Vec<Vec<f64>>,
}

pub fn ir_to_hir_ops(ir: &IR) -> Vec<HirOp> {
    ir.ops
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
        .collect()
}

pub fn simulate_statevector(ir: &IR, shots: usize) -> StateVectorSimResult {
    let n = ir.num_qubits as usize;
    let size = 1usize << n;
    let statevector = StateVector::new_zero(n);
    let mut backend = Backend::new(statevector);

    let raw_ops = ir_to_hir_ops(ir);
    let circuit_ops = passmanager(raw_ops, n);
    execute(circuit_ops, &mut backend);

    backend.get_state_mut().canonicalize();
    let sv = backend.get_state();
    let mut amplitudes = Vec::with_capacity(size);

    for i in 0..size {
        let amp = sv.amplitude[i];
        let prob = amp.norm_sqr();
        amplitudes.push(AmplitudeEntry {
            state: index_to_bin(i, n),
            index: i,
            real: amp.re,
            imag: amp.im,
            probability: prob,
        });
    }

    let counts = if shots > 0 {
        let raw_counts = sample_counts(sv, shots);
        let mut map = BTreeMap::new();
        for i in 0..size {
            if raw_counts[i] > 0 {
                map.insert(index_to_bin(i, n), raw_counts[i]);
            }
        }
        Some(map)
    } else {
        None
    };

    StateVectorSimResult {
        num_qubits: n,
        amplitudes,
        counts,
        shots,
    }
}

pub fn simulate_density_matrix(ir: &IR, trace_qubit: Option<usize>) -> DensityMatrixSimResult {
    let n = ir.num_qubits as usize;
    let sv_init = StateVector::new_zero(n);
    let dm = DensityMatrix::pure_state(&sv_init);

    let mut backend = Backend::new(dm);

    let raw_ops = ir_to_hir_ops(ir);
    let circuit_ops = passmanager(raw_ops, n);
    execute(circuit_ops, &mut backend);

    let final_dm = if let Some(q) = trace_qubit {
        DensityMatrix::partial_trace(backend.get_state(), q, n)
    } else {
        (*backend.get_state()).clone()
    };

    let dim = 1usize << final_dm.n;
    let mut matrix_real = vec![vec![0.0; dim]; dim];
    let mut matrix_imag = vec![vec![0.0; dim]; dim];

    for r in 0..dim {
        for c in 0..dim {
            let val = final_dm.data[r * dim + c];
            matrix_real[r][c] = val.re;
            matrix_imag[r][c] = val.im;
        }
    }

    DensityMatrixSimResult {
        num_qubits: final_dm.n,
        dimension: dim,
        traced_qubit: trace_qubit,
        matrix_real,
        matrix_imag,
    }
}

pub fn simulate_density_matrix_noisy(
    ir: &IR,
    trace_qubit: Option<usize>,
    noise: &NoiseModel,
) -> DensityMatrixSimResult {
    let n = ir.num_qubits as usize;
    let dm = DensityMatrix::new_zero(n);
    let mut backend = Backend::new(dm);

    let raw_ops = ir_to_hir_ops(ir);
    let circuit_ops = passmanager(raw_ops, n);

    for op in circuit_ops {
        match op {
            HirOp::Gate(g) => {
                backend.execute_gate(&g);
                if g.targets.len() == 1 && g.controls.is_empty() {
                    let target = g.targets[0];
                    if let Some(ch) = noise.get_1q_noise(g.kind, target) {
                        backend.get_state_mut().apply_noise_1q(target, ch);
                    }
                } else if g.kind == GateKind::CX || g.kind == GateKind::CZ {
                    let q0 = g.controls[0];
                    let q1 = g.targets[0];
                    if let Some(ch) = noise.get_2q_noise(g.kind, q0, q1) {
                        backend.get_state_mut().apply_noise_2q(q0, q1, ch);
                    }
                } else if g.targets.len() == 2 && g.controls.is_empty() {
                    let q0 = g.targets[0];
                    let q1 = g.targets[1];
                    if let Some(ch) = noise.get_2q_noise(g.kind, q0, q1) {
                        backend.get_state_mut().apply_noise_2q(q0, q1, ch);
                    }
                } else if g.controls.len() == 1 && g.targets.len() == 1 {
                    let q0 = g.controls[0];
                    let q1 = g.targets[0];
                    if let Some(ch) = noise.get_2q_noise(g.kind, q0, q1) {
                        backend.get_state_mut().apply_noise_2q(q0, q1, ch);
                    }
                }
            }
            HirOp::Measure(_) => {}
        }
    }

    let final_dm = if let Some(q) = trace_qubit {
        DensityMatrix::partial_trace(backend.get_state(), q, n)
    } else {
        (*backend.get_state()).clone()
    };

    let dim = 1usize << final_dm.n;
    let mut matrix_real = vec![vec![0.0; dim]; dim];
    let mut matrix_imag = vec![vec![0.0; dim]; dim];

    for r in 0..dim {
        for c in 0..dim {
            let val = final_dm.data[r * dim + c];
            matrix_real[r][c] = val.re;
            matrix_imag[r][c] = val.im;
        }
    }

    DensityMatrixSimResult {
        num_qubits: final_dm.n,
        dimension: dim,
        traced_qubit: trace_qubit,
        matrix_real,
        matrix_imag,
    }
}

fn apply_stochastic_kraus_1q(
    sv: &mut StateVector,
    target: usize,
    channel: &KrausChannel1Q,
    rng: &mut impl Rng,
) {
    if channel.operators.is_empty() {
        return;
    }
    if channel.operators.len() == 1 {
        let op = &channel.operators[0];
        sv.apply_unitary_1q_inplace(target, op[0], op[1], op[2], op[3]);
        sv.normalize();
        return;
    }

    let probs: Vec<f64> = if let Some(ref p_vec) = channel.probabilities {
        p_vec.clone()
    } else {
        let rho_local = sv.local_dm_1q(target);
        channel
            .operators
            .iter()
            .map(|op| {
                let m00 = op[0].norm_sqr() + op[2].norm_sqr();
                let m01 = op[0].conj() * op[1] + op[2].conj() * op[3];
                let m10 = op[1].conj() * op[0] + op[3].conj() * op[2];
                let m11 = op[1].norm_sqr() + op[3].norm_sqr();

                (m00 * rho_local[0].re
                    + m11 * rho_local[3].re
                    + (m01 * rho_local[2] + m10 * rho_local[1]).re)
                    .max(0.0)
            })
            .collect()
    };

    let sum_p: f64 = probs.iter().sum();
    if sum_p <= 1e-15 {
        return;
    }

    let r = rng.r#gen::<f64>() * sum_p;
    let mut acc = 0.0;
    let mut chosen_idx = probs.len() - 1;
    for (i, &p) in probs.iter().enumerate() {
        acc += p;
        if r <= acc {
            chosen_idx = i;
            break;
        }
    }

    let op = &channel.operators[chosen_idx];
    sv.apply_unitary_1q_inplace(target, op[0], op[1], op[2], op[3]);
    sv.normalize();
}

fn apply_stochastic_kraus_2q(
    sv: &mut StateVector,
    q0: usize,
    q1: usize,
    channel: &KrausChannel2Q,
    rng: &mut impl Rng,
) {
    if channel.operators.is_empty() {
        return;
    }
    if channel.operators.len() == 1 {
        sv.apply_unitary_2q_inplace(q0, q1, &channel.operators[0]);
        sv.normalize();
        return;
    }

    let probs: Vec<f64> = if let Some(ref p_vec) = channel.probabilities {
        p_vec.clone()
    } else {
        let rho_local = sv.local_dm_2q(q0, q1);
        channel
            .operators
            .iter()
            .map(|op| {
                let mut p = 0.0;
                for r in 0..4 {
                    for c in 0..4 {
                        let mut m_rc = Complex::new(0.0, 0.0);
                        for k in 0..4 {
                            m_rc += op[k * 4 + r].conj() * op[k * 4 + c];
                        }
                        p += (m_rc * rho_local[c * 4 + r]).re;
                    }
                }
                p.max(0.0)
            })
            .collect()
    };

    let sum_p: f64 = probs.iter().sum();
    if sum_p <= 1e-15 {
        return;
    }

    let r = rng.r#gen::<f64>() * sum_p;
    let mut acc = 0.0;
    let mut chosen_idx = probs.len() - 1;
    for (i, &p) in probs.iter().enumerate() {
        acc += p;
        if r <= acc {
            chosen_idx = i;
            break;
        }
    }

    let op = &channel.operators[chosen_idx];
    sv.apply_unitary_2q_inplace(q0, q1, op);
    sv.normalize();
}

fn simulate_single_trajectory(
    circuit: &[HirOp],
    n: usize,
    noise: &NoiseModel,
    rng: &mut impl Rng,
) -> (StateVector, String) {
    let mut sv = StateVector::new_zero(n);
    let mut has_explicit_measures = false;
    let mut classical_map: HashMap<usize, usize> = HashMap::new();

    for op in circuit {
        match op {
            HirOp::Gate(g) => {
                let mut b = Backend::new(sv);
                b.execute_gate(g);
                sv = b.state;

                if g.targets.len() == 1 && g.controls.is_empty() {
                    let target = g.targets[0];
                    if let Some(ch) = noise.get_1q_noise(g.kind, target) {
                        apply_stochastic_kraus_1q(&mut sv, target, ch, rng);
                    }
                } else if g.kind == GateKind::CX || g.kind == GateKind::CZ {
                    let q0 = g.controls[0];
                    let q1 = g.targets[0];
                    if let Some(ch) = noise.get_2q_noise(g.kind, q0, q1) {
                        apply_stochastic_kraus_2q(&mut sv, q0, q1, ch, rng);
                    }
                } else if g.targets.len() == 2 && g.controls.is_empty() {
                    let q0 = g.targets[0];
                    let q1 = g.targets[1];
                    if let Some(ch) = noise.get_2q_noise(g.kind, q0, q1) {
                        apply_stochastic_kraus_2q(&mut sv, q0, q1, ch, rng);
                    }
                } else if g.controls.len() == 1 && g.targets.len() == 1 {
                    let q0 = g.controls[0];
                    let q1 = g.targets[0];
                    if let Some(ch) = noise.get_2q_noise(g.kind, q0, q1) {
                        apply_stochastic_kraus_2q(&mut sv, q0, q1, ch, rng);
                    }
                }
            }
            HirOp::Measure(m) => {
                has_explicit_measures = true;
                sv.canonicalize();
                let q = m.qubit as usize;
                let mask = 1usize << q;
                let mut p0 = 0.0;
                for i in 0..sv.amplitude.len() {
                    if (i & mask) == 0 {
                        p0 += sv.amplitude[i].norm_sqr();
                    }
                }
                let r: f64 = rng.r#gen();
                let true_bit = if r < p0 { 0 } else { 1 };
                for i in 0..sv.amplitude.len() {
                    let bit = (i >> q) & 1;
                    if bit != true_bit {
                        sv.amplitude[i] = Complex::new(0.0, 0.0);
                    }
                }
                sv.normalize();

                let readout = noise.get_readout_error(q);
                let obs_bit = readout
                    .map(|e| e.apply(true_bit, rng.r#gen()))
                    .unwrap_or(true_bit);
                classical_map.insert(m.cbit as usize, obs_bit);
            }
        }
    }

    sv.canonicalize();

    let measured_str = if has_explicit_measures {
        let max_cbit = classical_map.keys().copied().max().unwrap_or(0);
        let mut s = String::with_capacity(max_cbit + 1);
        for c in (0..=max_cbit).rev() {
            let bit = classical_map.get(&c).copied().unwrap_or(0);
            s.push(if bit == 1 { '1' } else { '0' });
        }
        s
    } else {
        let size = 1usize << n;
        let r: f64 = rng.r#gen();
        let mut acc = 0.0;
        let mut chosen_i = size - 1;
        for i in 0..size {
            acc += sv.amplitude[i].norm_sqr();
            if r < acc {
                chosen_i = i;
                break;
            }
        }
        let mut chars: Vec<char> = index_to_bin(chosen_i, n).chars().collect();
        for q in 0..n {
            let char_idx = n - 1 - q;
            let b = if chars[char_idx] == '1' { 1 } else { 0 };
            if let Some(err) = noise.get_readout_error(q) {
                let obs_b = err.apply(b, rng.r#gen());
                chars[char_idx] = if obs_b == 1 { '1' } else { '0' };
            }
        }
        chars.into_iter().collect()
    };

    (sv, measured_str)
}

pub fn simulate_statevector_noisy(
    ir: &IR,
    shots: usize,
    noise: &NoiseModel,
) -> StateVectorSimResult {
    let n = ir.num_qubits as usize;
    let size = 1usize << n;
    let actual_shots = if shots == 0 { 1024 } else { shots };

    let raw_ops = ir_to_hir_ops(ir);
    let circuit_ops = passmanager(raw_ops, n);

    let results: Vec<(StateVector, String)> = (0..actual_shots)
        .into_par_iter()
        .map(|_| {
            let mut rng = rand::thread_rng();
            simulate_single_trajectory(&circuit_ops, n, noise, &mut rng)
        })
        .collect();

    let mut counts = BTreeMap::new();
    for (_, s) in &results {
        *counts.entry(s.clone()).or_insert(0usize) += 1;
    }

    let mut amplitudes = Vec::with_capacity(size);
    for i in 0..size {
        let state = index_to_bin(i, n);
        let count = counts.get(&state).copied().unwrap_or(0);
        let prob = count as f64 / actual_shots as f64;
        amplitudes.push(AmplitudeEntry {
            state,
            index: i,
            real: prob.sqrt(),
            imag: 0.0,
            probability: prob,
        });
    }

    StateVectorSimResult {
        num_qubits: n,
        amplitudes,
        counts: Some(counts),
        shots: actual_shots,
    }
}

impl StateVectorSimResult {
    pub fn to_display_string(&self) -> String {
        let mut out = String::new();
        out.push_str(&format!(
            "=== Quantum Statevector Simulation ({} Qubits) ===\n\n",
            self.num_qubits
        ));
        out.push_str("State Amplitudes & Probabilities:\n");
        for entry in &self.amplitudes {
            if entry.probability > 1e-9 {
                let sign = if entry.imag >= 0.0 { "+" } else { "-" };
                out.push_str(&format!(
                    "|{}> : {:.6} {} {:.6}i  (Prob: {:.4}%)\n",
                    entry.state,
                    entry.real,
                    sign,
                    entry.imag.abs(),
                    entry.probability * 100.0
                ));
            }
        }

        if let Some(counts) = &self.counts {
            out.push_str(&format!("\nMeasurement Sampling ({} Shots):\n", self.shots));
            out.push_str("{\n");
            for (state, count) in counts {
                let pct = (*count as f64 / self.shots as f64) * 100.0;
                out.push_str(&format!("  \"{}\": {}  ({:.2}%)\n", state, count, pct));
            }
            out.push_str("}\n");
        }

        out
    }
}

impl DensityMatrixSimResult {
    pub fn to_display_string(&self) -> String {
        let mut out = String::new();
        out.push_str(&format!(
            "=== Density Matrix Simulation ({} Qubits, {}x{} Matrix) ===\n",
            self.num_qubits, self.dimension, self.dimension
        ));
        if let Some(q) = self.traced_qubit {
            out.push_str(&format!("Partial trace applied to qubit q{}.\n", q));
        }
        out.push_str("\nDensity Matrix (Real + Imaginary):\n");
        for r in 0..self.dimension {
            for c in 0..self.dimension {
                let re = self.matrix_real[r][c];
                let im = self.matrix_imag[r][c];
                let sign = if im >= 0.0 { "+" } else { "-" };
                out.push_str(&format!("{:.4}{}{:.4}i  ", re, sign, im.abs()));
            }
            out.push_str("\n");
        }
        out
    }
}
