use crate::ir::hir::*;
use num_complex::Complex;
use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

/// Floating-point tolerance used for rotation and equality cancellation.
const ANGLE_EPS: f64 = 1e-12;

/// Single-qubit self-inverse gates supported by the optimizer.
#[inline]
fn is_self_inverse(kind: GateKind) -> bool {
    matches!(kind, GateKind::H | GateKind::X | GateKind::Z)
}

/// Parameterized single-qubit rotation gates.
#[inline]
fn is_rotation(kind: GateKind) -> bool {
    matches!(kind, GateKind::RX | GateKind::RY | GateKind::RZ)
}

/// Normalize an angle to approximately [-PI, PI).
#[inline]
fn normalize_angle(angle: f64) -> f64 {
    let mut a = angle % TAU;
    if a >= PI {
        a -= TAU;
    }
    if a < -PI {
        a += TAU;
    }
    if a.abs() < ANGLE_EPS { 0.0 } else { a }
}

/// Returns true if two gates operate on exactly the same qubit(s).
#[inline]
fn same_qubits(a: &HirGate, b: &HirGate) -> bool {
    a.targets == b.targets && a.controls == b.controls
}

// ---------------------------------------------------------------------------
// Matrix Math Utilities for Gate Fusion
// ---------------------------------------------------------------------------

type Mat2x2 = [Complex<f64>; 4];
type Mat4x4 = [Complex<f64>; 16];

#[inline]
pub fn mat2_mul(b: &Mat2x2, a: &Mat2x2) -> Mat2x2 {
    [
        b[0] * a[0] + b[1] * a[2],
        b[0] * a[1] + b[1] * a[3],
        b[2] * a[0] + b[3] * a[2],
        b[2] * a[1] + b[3] * a[3],
    ]
}

#[inline]
pub fn mat4_mul(b: &Mat4x4, a: &Mat4x4) -> Mat4x4 {
    let mut c = [Complex::new(0.0, 0.0); 16];
    for i in 0..4 {
        for j in 0..4 {
            let mut sum = Complex::new(0.0, 0.0);
            for k in 0..4 {
                sum += b[i * 4 + k] * a[k * 4 + j];
            }
            c[i * 4 + j] = sum;
        }
    }
    c
}

pub fn gate_to_matrix_1q(kind: GateKind, params: &[f64]) -> Option<Mat2x2> {
    match kind {
        GateKind::H => {
            let inv = Complex::new(FRAC_1_SQRT_2, 0.0);
            Some([inv, inv, inv, -inv])
        }
        GateKind::X => Some([
            Complex::new(0.0, 0.0),
            Complex::new(1.0, 0.0),
            Complex::new(1.0, 0.0),
            Complex::new(0.0, 0.0),
        ]),
        GateKind::Y => Some([
            Complex::new(0.0, 0.0),
            Complex::new(0.0, -1.0),
            Complex::new(0.0, 1.0),
            Complex::new(0.0, 0.0),
        ]),
        GateKind::Z => Some([
            Complex::new(1.0, 0.0),
            Complex::new(0.0, 0.0),
            Complex::new(0.0, 0.0),
            Complex::new(-1.0, 0.0),
        ]),
        GateKind::S => Some([
            Complex::new(1.0, 0.0),
            Complex::new(0.0, 0.0),
            Complex::new(0.0, 0.0),
            Complex::new(0.0, 1.0),
        ]),
        GateKind::T => Some([
            Complex::new(1.0, 0.0),
            Complex::new(0.0, 0.0),
            Complex::new(0.0, 0.0),
            Complex::new(FRAC_1_SQRT_2, FRAC_1_SQRT_2),
        ]),
        GateKind::RX => {
            let theta = params.first().copied().unwrap_or(0.0);
            let half = theta * 0.5;
            let c = Complex::new(half.cos(), 0.0);
            let s = Complex::new(0.0, -half.sin());
            Some([c, s, s, c])
        }
        GateKind::RY => {
            let theta = params.first().copied().unwrap_or(0.0);
            let half = theta * 0.5;
            let c = Complex::new(half.cos(), 0.0);
            let s = Complex::new(half.sin(), 0.0);
            Some([c, -s, s, c])
        }
        GateKind::RZ => {
            let theta = params.first().copied().unwrap_or(0.0);
            let half = theta * 0.5;
            let p0 = Complex::from_polar(1.0, -half);
            let p1 = Complex::from_polar(1.0, half);
            Some([p0, Complex::new(0.0, 0.0), Complex::new(0.0, 0.0), p1])
        }
        GateKind::Unitary1Q => {
            if params.len() >= 8 {
                Some([
                    Complex::new(params[0], params[1]),
                    Complex::new(params[2], params[3]),
                    Complex::new(params[4], params[5]),
                    Complex::new(params[6], params[7]),
                ])
            } else {
                None
            }
        }
        _ => None,
    }
}

pub fn embed_1q_into_2q(u: &Mat2x2, target_slot: usize) -> Mat4x4 {
    let mut out = [Complex::new(0.0, 0.0); 16];
    if target_slot == 0 {
        // Gate acts on q0 (least-significant bit in 2Q space): I (x) u
        for k in 0..2 {
            for i in 0..2 {
                for j in 0..2 {
                    out[(k * 2 + i) * 4 + (k * 2 + j)] = u[i * 2 + j];
                }
            }
        }
    } else {
        // Gate acts on q1 (most-significant bit in 2Q space): u (x) I
        for i in 0..2 {
            for j in 0..2 {
                for k in 0..2 {
                    out[(i * 2 + k) * 4 + (j * 2 + k)] = u[i * 2 + j];
                }
            }
        }
    }
    out
}

pub fn gate_to_matrix_2q(
    kind: GateKind,
    controls: &[usize],
    targets: &[usize],
    params: &[f64],
    q0: usize,
    q1: usize,
) -> Option<Mat4x4> {
    match kind {
        GateKind::CX => {
            let c = controls.first().copied()?;
            let t = targets.first().copied()?;
            let mut m = [Complex::new(0.0, 0.0); 16];
            for i in 0..4 {
                let b0 = i & 1;
                let b1 = (i >> 1) & 1;
                let bit_c = if c == q0 { b0 } else { b1 };
                let bit_t = if t == q0 { b0 } else { b1 };
                let new_bit_t = bit_t ^ bit_c;
                let out_b0 = if t == q0 { new_bit_t } else { b0 };
                let out_b1 = if t == q1 { new_bit_t } else { b1 };
                let j = out_b0 | (out_b1 << 1);
                m[j * 4 + i] = Complex::new(1.0, 0.0);
            }
            Some(m)
        }
        GateKind::CZ => {
            let mut m = [Complex::new(0.0, 0.0); 16];
            for i in 0..4 {
                m[i * 4 + i] = if i == 3 {
                    Complex::new(-1.0, 0.0)
                } else {
                    Complex::new(1.0, 0.0)
                };
            }
            Some(m)
        }
        GateKind::SWAP => {
            let mut m = [Complex::new(0.0, 0.0); 16];
            m[0] = Complex::new(1.0, 0.0); // |00> -> |00>
            m[1 * 4 + 2] = Complex::new(1.0, 0.0); // |10> -> |01>
            m[2 * 4 + 1] = Complex::new(1.0, 0.0); // |01> -> |10>
            m[3 * 4 + 3] = Complex::new(1.0, 0.0); // |11> -> |11>
            Some(m)
        }
        GateKind::Unitary2Q => {
            if params.len() >= 32 {
                let mut m = [Complex::new(0.0, 0.0); 16];
                for idx in 0..16 {
                    m[idx] = Complex::new(params[idx * 2], params[idx * 2 + 1]);
                }
                Some(m)
            } else {
                None
            }
        }
        _ => None,
    }
}

pub fn mat2_to_params(m: &Mat2x2) -> Vec<f64> {
    let mut p = Vec::with_capacity(8);
    for c in m {
        p.push(c.re);
        p.push(c.im);
    }
    p
}

pub fn mat4_to_params(m: &Mat4x4) -> Vec<f64> {
    let mut p = Vec::with_capacity(32);
    for c in m {
        p.push(c.re);
        p.push(c.im);
    }
    p
}

// ---------------------------------------------------------------------------
// Optimization Passes
// ---------------------------------------------------------------------------

/// Pass 1: Self-inverse peephole cancellation (H H -> I, X X -> I, Z Z -> I)
pub fn pass_self_inverse(circuit: Vec<HirOp>) -> Vec<HirOp> {
    let mut optimized: Vec<HirOp> = Vec::with_capacity(circuit.len());
    for op in circuit {
        match op {
            HirOp::Measure(m) => optimized.push(HirOp::Measure(m)),
            HirOp::Gate(gate) => {
                if let Some(HirOp::Gate(previous)) = optimized.last_mut() {
                    if gate.controls.is_empty()
                        && previous.controls.is_empty()
                        && is_self_inverse(gate.kind)
                        && gate.kind == previous.kind
                        && same_qubits(previous, &gate)
                    {
                        optimized.pop();
                        continue;
                    }
                }
                optimized.push(HirOp::Gate(gate));
            }
        }
    }
    optimized
}

/// Pass 2: Parameterized rotation fusion (RZ(a) RZ(b) -> RZ(a+b), RX(a) RX(b) -> RX(a+b), RY(a) RY(b) -> RY(a+b))
pub fn pass_rotation_fusion(circuit: Vec<HirOp>) -> Vec<HirOp> {
    let mut optimized: Vec<HirOp> = Vec::with_capacity(circuit.len());
    for op in circuit {
        match op {
            HirOp::Measure(m) => optimized.push(HirOp::Measure(m)),
            HirOp::Gate(gate) => {
                if let Some(HirOp::Gate(previous)) = optimized.last_mut() {
                    if gate.controls.is_empty()
                        && previous.controls.is_empty()
                        && is_rotation(gate.kind)
                        && gate.kind == previous.kind
                        && same_qubits(previous, &gate)
                    {
                        if let (Some(prev_angle), Some(curr_angle)) =
                            (previous.params.first(), gate.params.first())
                        {
                            let combined = normalize_angle(*prev_angle + *curr_angle);
                            if combined.abs() < ANGLE_EPS {
                                optimized.pop();
                            } else {
                                previous.params[0] = combined;
                            }
                            continue;
                        }
                    }
                }
                optimized.push(HirOp::Gate(gate));
            }
        }
    }
    optimized
}

/// Pass 3: Zero-angle rotation pruning (RZ(0) -> I, RX(0) -> I, RY(0) -> I)
pub fn pass_zero_angle_pruning(circuit: Vec<HirOp>) -> Vec<HirOp> {
    let mut optimized: Vec<HirOp> = Vec::with_capacity(circuit.len());
    for op in circuit {
        match op {
            HirOp::Measure(m) => optimized.push(HirOp::Measure(m)),
            HirOp::Gate(ref gate) => {
                if is_rotation(gate.kind) && gate.controls.is_empty() {
                    if let Some(angle) = gate.params.first() {
                        if angle.abs() < ANGLE_EPS {
                            continue;
                        }
                    }
                }
                optimized.push(op);
            }
        }
    }
    optimized
}

/// Pass 4: Multi-Qubit Gate Fusion Pass (P2 optimization)
/// Fuses consecutive single-qubit gates and adjacent 2-qubit interaction blocks into dense unitary matrices.
pub fn pass_gate_fusion(circuit: Vec<HirOp>, _num_qubits: usize) -> Vec<HirOp> {
    // Stage 1: Consecutive 1-qubit gate fusion on the same qubit
    let mut stage1: Vec<HirOp> = Vec::with_capacity(circuit.len());

    for op in circuit {
        match op {
            HirOp::Measure(m) => stage1.push(HirOp::Measure(m)),
            HirOp::Gate(gate) => {
                if gate.controls.is_empty() && gate.targets.len() == 1 {
                    let q = gate.targets[0];
                    if let Some(m2) = gate_to_matrix_1q(gate.kind, &gate.params) {
                        if let Some(HirOp::Gate(prev)) = stage1.last_mut() {
                            if prev.controls.is_empty()
                                && prev.targets.len() == 1
                                && prev.targets[0] == q
                            {
                                if let Some(m1) = gate_to_matrix_1q(prev.kind, &prev.params) {
                                    let fused = mat2_mul(&m2, &m1);
                                    prev.kind = GateKind::Unitary1Q;
                                    prev.params = mat2_to_params(&fused);
                                    continue;
                                }
                            }
                        }
                    }
                }
                stage1.push(HirOp::Gate(gate));
            }
        }
    }

    // Stage 2: 2-Qubit Pair Block Fusion
    let mut stage2: Vec<HirOp> = Vec::with_capacity(stage1.len());

    for op in stage1 {
        match op {
            HirOp::Measure(m) => stage2.push(HirOp::Measure(m)),
            HirOp::Gate(gate) => {
                let is_pair_candidate = (gate.kind == GateKind::CX
                    && gate.controls.len() == 1
                    && gate.targets.len() == 1)
                    || (gate.kind == GateKind::Unitary2Q && gate.targets.len() == 2)
                    || (gate.controls.is_empty() && gate.targets.len() == 1);

                if is_pair_candidate {
                    if let Some(HirOp::Gate(prev)) = stage2.last_mut() {
                        if prev.kind == GateKind::Unitary2Q && prev.targets.len() == 2 {
                            let q0 = prev.targets[0];
                            let q1 = prev.targets[1];

                            // Case A: Next is a 1Q gate on q0 or q1
                            if gate.controls.is_empty() && gate.targets.len() == 1 {
                                let t = gate.targets[0];
                                if t == q0 || t == q1 {
                                    if let Some(u1) = gate_to_matrix_1q(gate.kind, &gate.params) {
                                        let slot = if t == q0 { 0 } else { 1 };
                                        let u2_embed = embed_1q_into_2q(&u1, slot);
                                        if let Some(prev_m4) = gate_to_matrix_2q(
                                            prev.kind,
                                            &prev.controls,
                                            &prev.targets,
                                            &prev.params,
                                            q0,
                                            q1,
                                        ) {
                                            let fused_m4 = mat4_mul(&u2_embed, &prev_m4);
                                            prev.params = mat4_to_params(&fused_m4);
                                            continue;
                                        }
                                    }
                                }
                            }

                            // Case B: Next is a CX or 2Q gate on exactly {q0, q1}
                            if gate.kind == GateKind::CX
                                && gate.controls.len() == 1
                                && gate.targets.len() == 1
                            {
                                let c = gate.controls[0];
                                let t = gate.targets[0];
                                if (c == q0 && t == q1) || (c == q1 && t == q0) {
                                    if let Some(cx_m4) = gate_to_matrix_2q(
                                        gate.kind,
                                        &gate.controls,
                                        &gate.targets,
                                        &gate.params,
                                        q0,
                                        q1,
                                    ) {
                                        if let Some(prev_m4) = gate_to_matrix_2q(
                                            prev.kind,
                                            &prev.controls,
                                            &prev.targets,
                                            &prev.params,
                                            q0,
                                            q1,
                                        ) {
                                            let fused_m4 = mat4_mul(&cx_m4, &prev_m4);
                                            prev.params = mat4_to_params(&fused_m4);
                                            continue;
                                        }
                                    }
                                }
                            }
                        }

                        // Case C: Previous was a CX and current is a 1Q/2Q gate on the same pair
                        if prev.kind == GateKind::CX
                            && prev.controls.len() == 1
                            && prev.targets.len() == 1
                        {
                            let q0 = prev.controls[0];
                            let q1 = prev.targets[0];

                            if gate.controls.is_empty() && gate.targets.len() == 1 {
                                let t = gate.targets[0];
                                if t == q0 || t == q1 {
                                    if let Some(u1) = gate_to_matrix_1q(gate.kind, &gate.params) {
                                        let slot = if t == q0 { 0 } else { 1 };
                                        let u2_embed = embed_1q_into_2q(&u1, slot);
                                        if let Some(cx_m4) = gate_to_matrix_2q(
                                            prev.kind,
                                            &prev.controls,
                                            &prev.targets,
                                            &prev.params,
                                            q0,
                                            q1,
                                        ) {
                                            let fused_m4 = mat4_mul(&u2_embed, &cx_m4);
                                            prev.kind = GateKind::Unitary2Q;
                                            prev.targets = vec![q0, q1];
                                            prev.controls = vec![];
                                            prev.params = mat4_to_params(&fused_m4);
                                            continue;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                stage2.push(HirOp::Gate(gate));
            }
        }
    }

    stage2
}

/// Full Multi-Pass Optimization Pipeline
pub fn passmanager(circuit: Vec<HirOp>, q: usize) -> Vec<HirOp> {
    let p1 = pass_self_inverse(circuit);
    let p2 = pass_rotation_fusion(p1);
    let p3 = pass_zero_angle_pruning(p2);
    pass_gate_fusion(p3, q)
}
