use crate::cpu::backend::backend::Backend;
use crate::cpu::backend::quantum_backend::QuantumBackend;
use crate::cpu::density_matrix::density_matrix::DensityMatrix;
use crate::cpu::engine;
use crate::representation::bloch::{self, BlochVector};
use crate::ir::hir::{HirGate, HirMeasure, HirOp};
use crate::ir::ir::{IROp, IR};
use crate::noise::channel::{KrausChannel1Q, KrausChannel2Q};
use crate::noise::noise_model::{NoiseModel, NoiseOp};
use crate::pass_manager::passmanager::passmanager;
use crate::representation::index_to_bin;
use crate::cpu::state_vector::statevector::StateVector;
use num_complex::Complex;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rayon::prelude::*;
use serde::Serialize;
use std::collections::{BTreeMap, HashMap};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum AmplitudeOutput {
    Auto,

    Full,

    NonZero,

    None,
}

pub const AUTO_FULL_MAX_QUBITS: usize = 20;

#[derive(Debug, Clone, Serialize)]
pub struct SimOptions {
    pub optimize: bool,

    pub seed: Option<u64>,
    pub amplitudes: AmplitudeOutput,

    pub bloch: bool,
}

impl Default for SimOptions {
    fn default() -> Self {
        Self {
            optimize: true,
            seed: None,
            amplitudes: AmplitudeOutput::Auto,
            bloch: false,
        }
    }
}

impl SimOptions {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn seed(mut self, seed: u64) -> Self {
        self.seed = Some(seed);
        self
    }
    pub fn optimize(mut self, on: bool) -> Self {
        self.optimize = on;
        self
    }
    pub fn amplitudes(mut self, which: AmplitudeOutput) -> Self {
        self.amplitudes = which;
        self
    }
    pub fn bloch(mut self, on: bool) -> Self {
        self.bloch = on;
        self
    }
}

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

    pub seed: u64,

    pub method: String,

    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub bloch: Vec<BlochVector>,
    pub notes: Vec<String>,
}

impl StateVectorSimResult {
    pub fn frequency(&self, key: &str) -> f64 {
        match &self.counts {
            Some(c) if self.shots > 0 => c.get(key).copied().unwrap_or(0) as f64 / self.shots as f64,
            _ => 0.0,
        }
    }

    pub fn probability(&self, state: &str) -> f64 {
        if let Some(e) = self.amplitudes.iter().find(|e| e.state == state) {
            return e.probability;
        }
        match &self.counts {
            Some(c) if self.shots > 0 => c.get(state).copied().unwrap_or(0) as f64 / self.shots as f64,
            _ => 0.0,
        }
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct DensityMatrixSimResult {
    pub num_qubits: usize,
    pub dimension: usize,
    pub traced_qubit: Option<usize>,
    pub matrix_real: Vec<Vec<f64>>,
    pub matrix_imag: Vec<Vec<f64>>,

    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub bloch: Vec<BlochVector>,
    pub notes: Vec<String>,
}

pub fn simulate_statevector(ir: &IR, shots: usize) -> StateVectorSimResult {
    simulate_statevector_with(ir, shots, &SimOptions::default())
}

pub fn simulate_statevector_noisy(ir: &IR, shots: usize, noise: &NoiseModel) -> StateVectorSimResult {
    simulate_statevector_noisy_with(ir, shots, noise, &SimOptions::default())
}

pub fn simulate_density_matrix(ir: &IR, trace_qubit: Option<usize>) -> DensityMatrixSimResult {
    simulate_density_matrix_with(ir, trace_qubit, &SimOptions::default())
}

pub fn simulate_density_matrix_noisy(ir: &IR, trace_qubit: Option<usize>, noise: &NoiseModel) -> DensityMatrixSimResult {
    simulate_density_matrix_noisy_with(ir, trace_qubit, noise, &SimOptions::default())
}

pub fn ir_to_hir_ops(ir: &IR) -> Vec<HirOp> {
    ir.ops
        .iter()
        .map(|op| match op {
            IROp::Gate { kind, targets, controls, params } => HirOp::Gate(HirGate {
                kind: *kind,
                targets: targets.iter().map(|&t| t as usize).collect(),
                controls: controls.iter().map(|&c| c as usize).collect(),
                params: params.clone(),
            }),
            IROp::Measure { qubit, cbit } => HirOp::Measure(HirMeasure { qubit: *qubit, cbit: *cbit }),
        })
        .collect()
}

pub fn simulate_statevector_with(ir: &IR, shots: usize, opts: &SimOptions) -> StateVectorSimResult {
    run_statevector(ir, shots, None, opts)
}

pub fn simulate_statevector_noisy_with(ir: &IR, shots: usize, noise: &NoiseModel, opts: &SimOptions) -> StateVectorSimResult {
    run_statevector(ir, shots, Some(noise), opts)
}

pub fn simulate_density_matrix_with(ir: &IR, trace_qubit: Option<usize>, opts: &SimOptions) -> DensityMatrixSimResult {
    run_density_matrix(ir, trace_qubit, None, opts)
}

pub fn simulate_density_matrix_noisy_with(
    ir: &IR,
    trace_qubit: Option<usize>,
    noise: &NoiseModel,
    opts: &SimOptions,
) -> DensityMatrixSimResult {
    run_density_matrix(ir, trace_qubit, Some(noise), opts)
}

fn prepare_ops(ir: &IR, opts: &SimOptions, noise: Option<&NoiseModel>) -> Vec<HirOp> {
    let raw = ir_to_hir_ops(ir);
    let gate_noise = noise.is_some_and(|n| n.has_gate_noise());
    if opts.optimize && !gate_noise {
        passmanager(raw, ir.num_qubits as usize)
    } else {
        raw
    }
}

pub(crate) enum Measurements {
    None,

    Terminal(Vec<(usize, usize)>),

    MidCircuit,
}

fn analyse_measurements(ops: &[HirOp]) -> Measurements {
    let mut map = Vec::new();
    let mut measured = std::collections::HashSet::new();
    for op in ops {
        match op {
            HirOp::Measure(m) => {
                measured.insert(m.qubit as usize);
                map.push((m.qubit as usize, m.cbit as usize));
            }
            HirOp::Gate(g) => {
                if g.targets.iter().chain(g.controls.iter()).any(|q| measured.contains(q)) {
                    return Measurements::MidCircuit;
                }
            }
        }
    }
    if map.is_empty() { Measurements::None } else { Measurements::Terminal(map) }
}

fn num_cbits(ir: &IR, ops: &[HirOp]) -> usize {
    let max_used = ops
        .iter()
        .filter_map(|op| match op {
            HirOp::Measure(m) => Some(m.cbit as usize + 1),
            _ => None,
        })
        .max()
        .unwrap_or(0);
    (ir.num_cbits as usize).max(max_used)
}

pub(crate) fn register_key(bits: &[u8]) -> String {
    bits.iter().rev().map(|&b| if b == 1 { '1' } else { '0' }).collect()
}

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

pub(crate) fn stream_rng(seed: u64, id: u64) -> StdRng {
    StdRng::seed_from_u64(splitmix64(seed ^ splitmix64(id.wrapping_add(1))))
}

fn resolve_seed(opts: &SimOptions) -> u64 {
    opts.seed.unwrap_or_else(|| rand::thread_rng().r#gen())
}

pub fn sample_indices(probs: &[f64], shots: usize, seed: u64) -> HashMap<usize, usize> {
    let cdf = cumulative(probs);
    let total = *cdf.last().unwrap_or(&0.0);
    let mut counts = HashMap::new();
    if shots == 0 || total <= 0.0 {
        return counts;
    }
    const BLOCK: usize = 8192;
    let blocks = shots.div_ceil(BLOCK);
    let partial: Vec<HashMap<usize, usize>> = (0..blocks)
        .into_par_iter()
        .map(|b| {
            let mut rng = stream_rng(seed, (1u64 << 63) | b as u64);
            let mut local = HashMap::new();
            let n = BLOCK.min(shots - b * BLOCK);
            for _ in 0..n {
                let r = rng.r#gen::<f64>() * total;
                let i = cdf.partition_point(|&c| c <= r).min(cdf.len() - 1);
                *local.entry(i).or_insert(0) += 1;
            }
            local
        })
        .collect();
    for m in partial {
        for (k, v) in m {
            *counts.entry(k).or_insert(0) += v;
        }
    }
    counts
}

fn cumulative(p: &[f64]) -> Vec<f64> {
    const CH: usize = 1 << 14;
    if p.len() <= CH {
        let mut acc = 0.0;
        return p.iter().map(|&x| { acc += x; acc }).collect();
    }
    let mut out = p.to_vec();
    let sums: Vec<f64> = out
        .par_chunks_mut(CH)
        .map(|c| {
            let mut acc = 0.0;
            for x in c.iter_mut() {
                acc += *x;
                *x = acc;
            }
            acc
        })
        .collect();
    let mut offsets = Vec::with_capacity(sums.len());
    let mut acc = 0.0;
    for s in sums {
        offsets.push(acc);
        acc += s;
    }
    out.par_chunks_mut(CH).zip(offsets.par_iter()).for_each(|(c, &off)| {
        for x in c.iter_mut() {
            *x += off;
        }
    });
    out
}

fn sample_one(sv: &StateVector, rng: &mut impl Rng) -> usize {
    let r: f64 = rng.r#gen::<f64>() * sv.norm_sqr();
    let mut acc = 0.0;
    for (i, a) in sv.amplitude.iter().enumerate() {
        acc += a.norm_sqr();
        if r < acc {
            return i;
        }
    }
    sv.amplitude.len() - 1
}

pub(crate) fn apply_readout(bit: u8, q: usize, noise: Option<&NoiseModel>, rng: &mut impl Rng) -> u8 {
    match noise.and_then(|nm| nm.get_readout_error(q)) {
        Some(err) => err.apply(bit as usize, rng.r#gen()) as u8,
        None => bit,
    }
}

pub(crate) fn key_for_index(
    i: usize,
    n: usize,
    plan: &Measurements,
    ncb: usize,
    noise: Option<&NoiseModel>,
    rng: &mut impl Rng,
) -> String {
    match plan {
        Measurements::Terminal(map) => {
            let mut bits = vec![0u8; ncb];
            for &(q, cb) in map {
                let b = ((i >> q) & 1) as u8;
                bits[cb] = apply_readout(b, q, noise, rng);
            }
            register_key(&bits)
        }
        _ => {
            let bits: Vec<u8> = (0..n).map(|q| apply_readout(((i >> q) & 1) as u8, q, noise, rng)).collect();
            register_key(&bits)
        }
    }
}

fn run_statevector(ir: &IR, shots: usize, noise: Option<&NoiseModel>, opts: &SimOptions) -> StateVectorSimResult {
    let n = ir.num_qubits as usize;
    let seed = resolve_seed(opts);
    let ops = prepare_ops(ir, opts, noise);
    let plan = analyse_measurements(&ops);
    let ncb = num_cbits(ir, &ops);
    let gate_noise = noise.is_some_and(|nm| nm.has_gate_noise());
    let mut notes = Vec::new();

    let single_run = !gate_noise && !matches!(plan, Measurements::MidCircuit);
    if single_run {
        let mut sv = engine::evolve_statevector(n, &ops);
        sv.canonicalize();
        let bloch = if opts.bloch { (0..n).map(|q| sv.bloch_vector(q)).collect() } else { Vec::new() };

        let counts = if shots > 0 {
            let probs: Vec<f64> = sv.amplitude.par_iter().map(|a| a.norm_sqr()).collect();
            let idx_counts = sample_indices(&probs, shots, seed);
            let mut map: BTreeMap<String, usize> = BTreeMap::new();
            let has_readout = noise.is_some_and(|nm| nm.default_readout.is_some() || !nm.readout_errors.is_empty());
            if has_readout {
                notes.push("Amplitudes are the exact state before measurement; counts include readout error.".into());

                let mut rng = stream_rng(seed, u64::MAX - 1);
                let mut keys: Vec<_> = idx_counts.into_iter().collect();
                keys.sort_unstable();
                for (i, c) in keys {
                    for _ in 0..c {
                        *map.entry(key_for_index(i, n, &plan, ncb, noise, &mut rng)).or_insert(0) += 1;
                    }
                }
            } else {
                let mut rng = stream_rng(seed, 0);
                for (i, c) in idx_counts {
                    *map.entry(key_for_index(i, n, &plan, ncb, None, &mut rng)).or_insert(0) += c;
                }
            }
            Some(map)
        } else {
            None
        };

        let amplitudes = amplitude_list(&sv, opts.amplitudes, &mut notes);
        return StateVectorSimResult {
            num_qubits: n,
            amplitudes,
            counts,
            shots,
            seed,
            method: "statevector".into(),
            bloch,
            notes,
            };
    }

    let shots = if shots == 0 {
        notes.push("shots = 0 is not meaningful for a noisy or mid-circuit-measured circuit; ran 1024 shots".into());
        1024
    } else {
        shots
    };
    if gate_noise {
        notes.push("Monte Carlo trajectories: each shot is one noisy run, so there is no single final statevector. Use simulate_dm_noisy for the exact mixed state.".into());
    } else {
        notes.push("Mid-circuit measurement: each shot collapses differently, so there is no single final statevector.".into());
    }

    let empty = NoiseModel::new();
    let nm = noise.unwrap_or(&empty);
    let split = ops
        .iter()
        .position(|op| match op {
            HirOp::Measure(_) => true,
            HirOp::Gate(g) => !nm.noise_after(g).is_empty(),
        })
        .unwrap_or(ops.len());
    let mut backend = Backend::new(StateVector::new_zero(n));
    for op in &ops[..split] {
        if let HirOp::Gate(g) = op {
            backend.execute_gate(g);
        }
    }
    let prefix_state = backend.state;
    let rest = &ops[split..];

    let counts = (0..shots)
        .into_par_iter()
        .fold(HashMap::<String, usize>::new, |mut acc, shot| {
            let mut rng = stream_rng(seed, shot as u64);
            let key = run_trajectory(prefix_state.clone(), rest, n, ncb, &plan, nm, noise, &mut rng);
            *acc.entry(key).or_insert(0) += 1;
            acc
        })
        .reduce(HashMap::new, |mut a, b| {
            for (k, v) in b {
                *a.entry(k).or_insert(0) += v;
            }
            a
        });

    StateVectorSimResult {
        num_qubits: n,
        amplitudes: Vec::new(),
        counts: Some(counts.into_iter().collect()),
        shots,
        seed,
        method: "trajectories".into(),
        bloch: Vec::new(),
        notes,
    }
}

#[allow(clippy::too_many_arguments)]
fn run_trajectory(
    mut sv: StateVector,
    ops: &[HirOp],
    n: usize,
    ncb: usize,
    plan: &Measurements,
    nm: &NoiseModel,
    noise: Option<&NoiseModel>,
    rng: &mut impl Rng,
) -> String {
    let mid = matches!(plan, Measurements::MidCircuit);
    let mut bits = vec![0u8; ncb];
    for op in ops {
        match op {
            HirOp::Gate(g) => {
                let mut b = Backend::new(sv);
                b.execute_gate(g);
                sv = b.state;
                for nop in nm.noise_after(g) {
                    match nop {
                        NoiseOp::One(q, ch) => apply_stochastic_kraus_1q(&mut sv, q, ch, rng),
                        NoiseOp::Two(a, c, ch) => apply_stochastic_kraus_2q(&mut sv, a, c, ch, rng),
                    }
                }
            }
            HirOp::Measure(m) if mid => {
                let q = m.qubit as usize;
                let p1 = sv.prob_one(q);
                let outcome = if rng.r#gen::<f64>() < p1 { 1u8 } else { 0u8 };
                sv.collapse(q, outcome as usize, if outcome == 1 { p1 } else { 1.0 - p1 });
                bits[m.cbit as usize] = apply_readout(outcome, q, noise, rng);
            }
            HirOp::Measure(_) => {}
        }
    }
    if mid {
        return register_key(&bits);
    }
    sv.canonicalize();
    let i = sample_one(&sv, rng);
    key_for_index(i, n, plan, ncb, noise, rng)
}

fn choose(probs: &[f64], rng: &mut impl Rng) -> Option<usize> {
    let total: f64 = probs.iter().sum();
    if total <= 1e-15 {
        return None;
    }
    let r = rng.r#gen::<f64>() * total;
    let mut acc = 0.0;
    for (i, &p) in probs.iter().enumerate() {
        acc += p;
        if r < acc {
            return Some(i);
        }
    }
    Some(probs.len() - 1)
}

fn apply_stochastic_kraus_1q(sv: &mut StateVector, target: usize, channel: &KrausChannel1Q, rng: &mut impl Rng) {
    if channel.operators.is_empty() {
        return;
    }
    let probs: Vec<f64> = match &channel.probabilities {
        Some(p) => p.clone(),
        None if channel.operators.len() == 1 => vec![1.0],
        None => {
            let rho = sv.local_dm_1q(target);
            channel
                .operators
                .iter()
                .map(|op| {
                    let m00 = op[0].norm_sqr() + op[2].norm_sqr();
                    let m01 = op[0].conj() * op[1] + op[2].conj() * op[3];
                    let m10 = op[1].conj() * op[0] + op[3].conj() * op[2];
                    let m11 = op[1].norm_sqr() + op[3].norm_sqr();
                    (m00 * rho[0].re + m11 * rho[3].re + (m01 * rho[2] + m10 * rho[1]).re).max(0.0)
                })
                .collect()
        }
    };
    if let Some(k) = choose(&probs, rng) {
        let op = &channel.operators[k];
        sv.apply_unitary_1q_inplace(target, op[0], op[1], op[2], op[3]);
        sv.normalize();
    }
}

fn apply_stochastic_kraus_2q(sv: &mut StateVector, q0: usize, q1: usize, channel: &KrausChannel2Q, rng: &mut impl Rng) {
    if channel.operators.is_empty() {
        return;
    }
    let probs: Vec<f64> = match &channel.probabilities {
        Some(p) => p.clone(),
        None if channel.operators.len() == 1 => vec![1.0],
        None => {
            let rho = sv.local_dm_2q(q0, q1);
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
                            p += (m_rc * rho[c * 4 + r]).re;
                        }
                    }
                    p.max(0.0)
                })
                .collect()
        }
    };
    if let Some(k) = choose(&probs, rng) {
        sv.apply_unitary_2q_inplace(q0, q1, &channel.operators[k]);
        sv.normalize();
    }
}

fn amplitude_list(sv: &StateVector, which: AmplitudeOutput, notes: &mut Vec<String>) -> Vec<AmplitudeEntry> {
    let n = sv.n;
    let which = match which {
        AmplitudeOutput::Auto if n <= AUTO_FULL_MAX_QUBITS => AmplitudeOutput::Full,
        AmplitudeOutput::Auto => {
            notes.push(format!(
                "Amplitude list omitted for {n} qubits (more than {AUTO_FULL_MAX_QUBITS}); request AmplitudeOutput::NonZero or ::Full to include it."
            ));
            AmplitudeOutput::None
        }
        w => w,
    };
    let entry = |i: usize| {
        let a = sv.amplitude[i];
        AmplitudeEntry { state: index_to_bin(i, n), index: i, real: a.re, imag: a.im, probability: a.norm_sqr() }
    };
    match which {
        AmplitudeOutput::None | AmplitudeOutput::Auto => Vec::new(),
        AmplitudeOutput::Full => (0..sv.amplitude.len()).into_par_iter().map(entry).collect(),
        AmplitudeOutput::NonZero => (0..sv.amplitude.len())
            .into_par_iter()
            .filter(|&i| sv.amplitude[i].norm_sqr() > 1e-14)
            .map(entry)
            .collect(),
    }
}

fn run_density_matrix(
    ir: &IR,
    trace_qubit: Option<usize>,
    noise: Option<&NoiseModel>,
    opts: &SimOptions,
) -> DensityMatrixSimResult {
    let n = ir.num_qubits as usize;
    let ops = prepare_ops(ir, opts, noise);
    let notes = Vec::new();
    let state = engine::evolve_density_matrix(n, &ops, noise);
    let final_dm = match trace_qubit {
        Some(q) => DensityMatrix::partial_trace(&state, q, n),
        None => state,
    };
    let dim = final_dm.dim();
    let bloch = if opts.bloch { (0..final_dm.n).map(|q| final_dm.bloch_vector(q)).collect() } else { Vec::new() };
    let mut matrix_real = vec![vec![0.0; dim]; dim];
    let mut matrix_imag = vec![vec![0.0; dim]; dim];
    for r in 0..dim {
        for c in 0..dim {
            let v = final_dm.data[r * dim + c];
            matrix_real[r][c] = v.re;
            matrix_imag[r][c] = v.im;
        }
    }
    DensityMatrixSimResult {
        num_qubits: final_dm.n,
        dimension: dim,
        traced_qubit: trace_qubit,
        matrix_real,
        matrix_imag,
        bloch,
        notes,
    }
}

impl StateVectorSimResult {
    pub fn bloch_vectors(&self) -> Vec<BlochVector> {
        if !self.bloch.is_empty() || self.amplitudes.is_empty() {
            return self.bloch.clone();
        }
        let zero = Complex::new(0.0, 0.0);
        let mut amp = vec![zero; 1usize << self.num_qubits];
        for e in &self.amplitudes {
            amp[e.index] = Complex::new(e.real, e.imag);
        }
        (0..self.num_qubits)
            .map(|q| {
                let s = 1usize << q;
                let (mut r00, mut r11, mut r01) = (0.0, 0.0, zero);
                for i in (0..amp.len()).filter(|i| i & s == 0) {
                    r00 += amp[i].norm_sqr();
                    r11 += amp[i | s].norm_sqr();
                    r01 += amp[i] * amp[i | s].conj();
                }
                BlochVector::from_rho(r00, r11, r01)
            })
            .collect()
    }

    pub fn bloch_svg(&self) -> String {
        let v = self.bloch_vectors();
        if v.is_empty() { String::new() } else { bloch::bloch_svg(&v, None) }
    }

    pub fn show_bloch(&self) {
        let svg = self.bloch_svg();
        if !svg.is_empty() {
            bloch::show_svg_in_notebook(&svg);
        } else if self.method == "trajectories" {
            println!("No Bloch spheres: this run used trajectories (noise or mid-circuit measurement), so there is no single final state. Use simulate_dm / simulate_dm_noisy.");
        } else {
            println!("No Bloch spheres: no amplitudes were kept. Simulate with SimOptions::new().bloch(true).");
        }
    }

    pub fn to_display_string(&self) -> String {
        let mut out = String::new();
        let label = match self.method.as_str() {
            "trajectories" => "Trajectory",
            _ => "Statevector",
        };
        out.push_str(&format!("=== Quantum {} Simulation ({} Qubits) ===\n", label, self.num_qubits));
        out.push('\n');
        if !self.amplitudes.is_empty() {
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
        }
        if !self.bloch.is_empty() {
            out.push('\n');
            out.push_str(&bloch::bloch_table(&self.bloch));
        }
        if let Some(counts) = &self.counts {
            out.push_str(&format!("\nMeasurement Sampling ({} Shots, seed {}):\n", self.shots, self.seed));
            out.push_str("{\n");
            for (state, count) in counts {
                let pct = (*count as f64 / self.shots.max(1) as f64) * 100.0;
                out.push_str(&format!("  \"{}\": {}  ({:.2}%)\n", state, count, pct));
            }
            out.push_str("}\n");
        }
        for note in &self.notes {
            out.push_str(&format!("Note: {}\n", note));
        }
        out
    }
}

impl DensityMatrixSimResult {
    pub fn bloch_vectors(&self) -> Vec<BlochVector> {
        if !self.bloch.is_empty() {
            return self.bloch.clone();
        }
        (0..self.num_qubits)
            .map(|q| {
                let s = 1usize << q;
                let (mut r00, mut r11, mut r01) = (0.0, 0.0, Complex::new(0.0, 0.0));
                for i in (0..self.dimension).filter(|i| i & s == 0) {
                    r00 += self.matrix_real[i][i];
                    r11 += self.matrix_real[i | s][i | s];
                    r01 += Complex::new(self.matrix_real[i][i | s], self.matrix_imag[i][i | s]);
                }
                BlochVector::from_rho(r00, r11, r01)
            })
            .collect()
    }

    pub fn bloch_svg(&self) -> String {
        bloch::bloch_svg(&self.bloch_vectors(), None)
    }

    pub fn show_bloch(&self) {
        bloch::show_svg_in_notebook(&self.bloch_svg());
    }

    pub fn purity(&self) -> f64 {
        let mut s = 0.0;
        for r in 0..self.dimension {
            for c in 0..self.dimension {
                s += self.matrix_real[r][c].powi(2) + self.matrix_imag[r][c].powi(2);
            }
        }
        s
    }

    pub fn probabilities(&self) -> Vec<f64> {
        (0..self.dimension).map(|i| self.matrix_real[i][i]).collect()
    }

    pub fn expectation_z(&self, qubit: usize) -> f64 {
        (0..self.dimension)
            .map(|i| if (i >> qubit) & 1 == 0 { self.matrix_real[i][i] } else { -self.matrix_real[i][i] })
            .sum()
    }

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
            out.push('\n');
        }
        if !self.bloch.is_empty() {
            out.push('\n');
            out.push_str(&bloch::bloch_table(&self.bloch));
        }
        for note in &self.notes {
            out.push_str(&format!("Note: {}\n", note));
        }
        out
    }
}

impl StateVectorSimResult {
    fn exact_state(&self, caller: &str) -> Vec<Complex<f64>> {
        assert!(
            !self.amplitudes.is_empty(),
            "{caller}: this result has no amplitude list. Noisy and mid-circuit-measured runs \
             have none, and above {AUTO_FULL_MAX_QUBITS} qubits it is left out unless \
             SimOptions::amplitudes(AmplitudeOutput::Full) is set"
        );
        let mut state = vec![Complex::new(0.0, 0.0); 1usize << self.num_qubits];
        for e in &self.amplitudes {
            state[e.index] = Complex::new(e.real, e.imag);
        }
        state
    }

    pub fn fidelity(&self, other: &StateVectorSimResult) -> f64 {
        assert_eq!(
            self.num_qubits, other.num_qubits,
            "fidelity: results have different numbers of qubits ({} vs {})",
            self.num_qubits, other.num_qubits
        );
        let a = self.exact_state("fidelity");
        let b = other.exact_state("fidelity");
        let overlap: Complex<f64> = b.iter().zip(&a).map(|(b, a)| b.conj() * *a).sum();
        overlap.norm_sqr()
    }
}

impl DensityMatrixSimResult {
    pub fn fidelity_with_state(&self, psi: &StateVectorSimResult) -> f64 {
        let amps = psi.exact_state("fidelity_with_state");
        assert_eq!(
            self.dimension,
            amps.len(),
            "fidelity_with_state: density matrix dimension {} does not match state dimension {}",
            self.dimension,
            amps.len()
        );
        let dim = self.dimension;
        let mut sum = Complex::new(0.0, 0.0);
        for r in 0..dim {
            let mut row = Complex::new(0.0, 0.0);
            for c in 0..dim {
                row += Complex::new(self.matrix_real[r][c], self.matrix_imag[r][c]) * amps[c];
            }
            sum += amps[r].conj() * row;
        }
        sum.re
    }
}
