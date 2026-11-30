use crate::cpu::backend::backend::*;
use crate::cpu::gates::cnot::cnot_dm::cnotgate;
use crate::cpu::gates::cswap::cswap_dm::cswap_gate;
use crate::cpu::gates::cz::cz_dm::czgate;
use crate::cpu::gates::h::h_dm::hgate;
use crate::cpu::gates::rx::rx_dm::rxgate;
use crate::cpu::gates::ry::ry_dm::rygate;
use crate::cpu::gates::rz::rz_dm::rzgate;
use crate::cpu::gates::s::s_dm::sgate;
use crate::cpu::gates::swap::swap_dm::swap_gate;
use crate::cpu::gates::t::t_dm::tgate;
use crate::cpu::gates::x::x_dm::xgate;
use crate::cpu::gates::y::y_dm::ygate;
use crate::cpu::gates::z::z_dm::zgate;
use crate::noise::channel::{Channel1QKind, Channel2QKind, KrausChannel1Q, KrausChannel2Q};
use crate::noise::noise_model::NoiseOp;
use crate::cpu::state_vector::statevector::{insert_two_zero_bits, SendPtr, StateVector};
use num_complex::Complex;
use rayon::prelude::*;

type C = Complex<f64>;
const ZERO: C = Complex::new(0.0, 0.0);
const ONE: C = Complex::new(1.0, 0.0);

#[derive(Clone)]
pub struct DensityMatrix {
    pub n: usize,
    pub data: Vec<Complex<f64>>,
}

impl DensityMatrix {
    pub fn new_zero(n: usize) -> Self {
        let dim = 1usize << n;
        let mut data = vec![ZERO; dim * dim];
        data[0] = ONE;
        Self { n, data }
    }

    pub fn pure_state(sv: &StateVector) -> Self {
        let mut sv = sv.clone();
        sv.canonicalize();
        let dim = 1usize << sv.n;
        let amp = &sv.amplitude;
        let mut data = vec![ZERO; dim * dim];
        data.par_chunks_mut(dim).enumerate().for_each(|(i, row)| {
            for j in 0..dim {
                row[j] = amp[i] * amp[j].conj();
            }
        });
        Self { n: sv.n, data }
    }

    pub fn maximally_mixed(n: usize) -> Self {
        let dim = 1usize << n;
        let mut data = vec![ZERO; dim * dim];
        let val = Complex::new(1.0 / dim as f64, 0.0);
        for i in 0..dim {
            data[i * dim + i] = val;
        }
        Self { n, data }
    }

    #[inline]

    pub fn bloch_vector(&self, q: usize) -> crate::representation::bloch::BlochVector {
        let (d, s) = (self.dim(), 1usize << q);
        let (mut r00, mut r11, mut r01) = (0.0, 0.0, Complex::new(0.0, 0.0));
        for i in (0..d).filter(|i| i & s == 0) {
            r00 += self.data[i * d + i].re;
            r11 += self.data[(i | s) * d + (i | s)].re;
            r01 += self.data[i * d + (i | s)];
        }
        crate::representation::bloch::BlochVector::from_rho(r00, r11, r01)
    }

    pub fn dim(&self) -> usize {
        1usize << self.n
    }

    pub fn partial_trace(dm: &DensityMatrix, x: usize, _q: usize) -> DensityMatrix {
        assert!(dm.n > 0, "Cannot take partial trace of a 0-qubit system");
        assert!(x < dm.n, "Traced qubit index out of range");
        let out_n = dm.n - 1;
        let dim_full = 1usize << dm.n;
        let dim_red = 1usize << out_n;
        let low_mask = (1usize << x) - 1;
        let insert = |v: usize, b: usize| ((v & !low_mask) << 1) | (b << x) | (v & low_mask);
        let mut data = vec![ZERO; dim_red * dim_red];
        data.par_chunks_mut(dim_red.max(1)).enumerate().for_each(|(r, row)| {
            let (r0, r1) = (insert(r, 0), insert(r, 1));
            for c in 0..dim_red {
                let (c0, c1) = (insert(c, 0), insert(c, 1));
                row[c] = dm.data[r0 * dim_full + c0] + dm.data[r1 * dim_full + c1];
            }
        });
        DensityMatrix { n: out_n, data }
    }

    pub fn print_dm(dm: &DensityMatrix) {
        let dim = dm.dim();
        for r in 0..dim {
            for c in 0..dim {
                print!("{:.6}   ", dm.data[r * dim + c]);
            }
            println!();
        }
    }

    pub fn trace(&self) -> Complex<f64> {
        let dim = self.dim();
        (0..dim).map(|i| self.data[i * dim + i]).sum()
    }

    pub fn purity(&self) -> f64 {
        self.data.par_iter().map(|z| z.norm_sqr()).sum()
    }

    pub fn fidelity_with_state(&self, psi: &StateVector) -> f64 {
        assert_eq!(
            self.n, psi.n,
            "fidelity_with_state: density matrix has {} qubits, state has {}",
            self.n, psi.n
        );
        let dim = 1usize << self.n;
        let amps: Vec<Complex<f64>> = (0..dim).map(|i| psi.logical_amplitude(i)).collect();
        let mut sum = Complex::new(0.0, 0.0);
        for r in 0..dim {
            let mut row = Complex::new(0.0, 0.0);
            for c in 0..dim {
                row += self.data[r * dim + c] * amps[c];
            }
            sum += amps[r].conj() * row;
        }
        sum.re
    }

    pub fn diagonal_probabilities(&self) -> Vec<f64> {
        let dim = self.dim();
        (0..dim).map(|i| self.data[i * dim + i].re.max(0.0)).collect()
    }

    #[inline(always)]
    pub fn for_each_block1<F>(&mut self, target: usize, ctrl_mask: usize, f: F)
    where
        F: Fn(&mut [C; 4], bool, bool) + Sync + Send,
    {
        assert!(target < self.n, "Target qubit out of range");
        let dim = self.dim();
        let half = dim >> 1;
        let bit = 1usize << target;
        let low = bit - 1;
        let ptr = SendPtr(self.data.as_mut_ptr());
        let row_task = move |rp: usize| {
            let p = ptr.get();
            let r0 = ((rp & !low) << 1) | (rp & low);
            let r1 = r0 | bit;
            let rc = r0 & ctrl_mask == ctrl_mask;
            for cp in 0..half {
                let c0 = ((cp & !low) << 1) | (cp & low);
                let c1 = c0 | bit;
                let cc = c0 & ctrl_mask == ctrl_mask;
                let idx = [r0 * dim + c0, r0 * dim + c1, r1 * dim + c0, r1 * dim + c1];

                unsafe {
                    let mut b = [*p.add(idx[0]), *p.add(idx[1]), *p.add(idx[2]), *p.add(idx[3])];
                    f(&mut b, rc, cc);
                    for j in 0..4 {
                        *p.add(idx[j]) = b[j];
                    }
                }
            }
        };
        par_rows(half, dim, row_task);
    }

    #[inline(always)]
    pub fn for_each_block2<F>(&mut self, q0: usize, q1: usize, ctrl_mask: usize, f: F)
    where
        F: Fn(&mut [C; 16], bool, bool) + Sync + Send,
    {
        assert!(q0 < self.n && q1 < self.n && q0 != q1, "Invalid 2-qubit targets");
        let dim = self.dim();
        let quarter = dim >> 2;
        let (lo, hi) = (q0.min(q1), q0.max(q1));
        let (s0, s1) = (1usize << q0, 1usize << q1);
        let ptr = SendPtr(self.data.as_mut_ptr());
        let row_task = move |rq: usize| {
            let p = ptr.get();
            let rb = insert_two_zero_bits(rq, lo, hi);
            let rows = [rb, rb | s0, rb | s1, rb | s0 | s1];
            let rc = rb & ctrl_mask == ctrl_mask;
            for cq in 0..quarter {
                let cb = insert_two_zero_bits(cq, lo, hi);
                let cols = [cb, cb | s0, cb | s1, cb | s0 | s1];
                let cc = cb & ctrl_mask == ctrl_mask;
                let mut b = [ZERO; 16];

                unsafe {
                    for i in 0..4 {
                        for j in 0..4 {
                            b[i * 4 + j] = *p.add(rows[i] * dim + cols[j]);
                        }
                    }
                    f(&mut b, rc, cc);
                    for i in 0..4 {
                        for j in 0..4 {
                            *p.add(rows[i] * dim + cols[j]) = b[i * 4 + j];
                        }
                    }
                }
            }
        };
        par_rows(quarter, dim, row_task);
    }

    pub fn apply_controlled_unitary_1q(&mut self, controls: &[usize], target: usize, u: &[C; 4]) {
        let mask = self.control_mask(controls, &[target]);
        let u = *u;
        if u[1] == ZERO && u[2] == ZERO {
            let (d0, d1) = (u[0], u[3]);
            self.for_each_block1(target, mask, move |b, rc, cc| {
                let (l0, l1) = if rc { (d0, d1) } else { (ONE, ONE) };
                let (r0, r1) = if cc { (d0.conj(), d1.conj()) } else { (ONE, ONE) };
                b[0] *= l0 * r0;
                b[1] *= l0 * r1;
                b[2] *= l1 * r0;
                b[3] *= l1 * r1;
            });
            return;
        }
        let ud = [u[0].conj(), u[2].conj(), u[1].conj(), u[3].conj()];
        self.for_each_block1(target, mask, move |b, rc, cc| {
            if rc {
                *b = mul2(&u, b);
            }
            if cc {
                *b = mul2(b, &ud);
            }
        });
    }

    pub fn apply_controlled_unitary_2q(&mut self, controls: &[usize], q0: usize, q1: usize, u: &[C; 16]) {
        let mask = self.control_mask(controls, &[q0, q1]);
        let u = *u;
        let ud = dagger4(&u);
        self.for_each_block2(q0, q1, mask, move |b, rc, cc| {
            if rc {
                *b = mul4(&u, b);
            }
            if cc {
                *b = mul4(b, &ud);
            }
        });
    }

    fn control_mask(&self, controls: &[usize], targets: &[usize]) -> usize {
        let mut mask = 0usize;
        for &c in controls {
            assert!(c < self.n && !targets.contains(&c), "Invalid control qubit");
            mask |= 1usize << c;
        }
        mask
    }

    pub fn measure_nonselective(&mut self, q: usize) {
        self.for_each_block1(q, 0, |b, _, _| {
            b[1] = ZERO;
            b[2] = ZERO;
        });
    }

    pub fn apply_noise_1q(&mut self, target: usize, channel: &KrausChannel1Q) {
        match &channel.kind {
            Channel1QKind::Depolarizing { p } => self.apply_depolarizing_1q_fast(target, *p),
            Channel1QKind::BitFlip { p } => self.apply_bit_flip_1q_fast(target, *p),
            Channel1QKind::PhaseFlip { p } => self.apply_phase_flip_1q_fast(target, *p),
            Channel1QKind::BitPhaseFlip { p } => self.apply_bit_phase_flip_1q_fast(target, *p),
            Channel1QKind::AmplitudeDamping { gamma } => self.apply_amplitude_damping_1q_fast(target, *gamma),
            Channel1QKind::PhaseDamping { lambda } => self.apply_phase_damping_1q_fast(target, *lambda),
            Channel1QKind::Pauli { px, py, pz } => self.apply_pauli_1q_fast(target, *px, *py, *pz),
            Channel1QKind::Generic | Channel1QKind::ThermalRelaxation { .. } => {
                self.apply_kraus_1q(target, channel)
            }
        }
    }

    pub fn apply_noise_2q(&mut self, target0: usize, target1: usize, channel: &KrausChannel2Q) {
        match &channel.kind {
            Channel2QKind::Depolarizing { p } => self.apply_depolarizing_2q_fast(target0, target1, *p),
            Channel2QKind::Generic => self.apply_kraus_2q(target0, target1, channel),
        }
    }

    pub fn apply_noise_ops(&mut self, ops: &[NoiseOp]) {
        for op in ops {
            match *op {
                NoiseOp::One(q, ch) => self.apply_noise_1q(q, ch),
                NoiseOp::Two(a, b, ch) => self.apply_noise_2q(a, b, ch),
            }
        }
    }

    pub fn apply_depolarizing_1q_fast(&mut self, target: usize, p: f64) {
        if p <= 0.0 {
            return;
        }
        let (stay, cross, off) = (1.0 - 2.0 * p / 3.0, 2.0 * p / 3.0, 1.0 - 4.0 * p / 3.0);
        self.for_each_block1(target, 0, move |b, _, _| {
            let (b00, b11) = (b[0], b[3]);
            b[0] = b00 * stay + b11 * cross;
            b[3] = b11 * stay + b00 * cross;
            b[1] *= off;
            b[2] *= off;
        });
    }

    pub fn apply_pauli_1q_fast(&mut self, target: usize, px: f64, py: f64, pz: f64) {
        let pi = 1.0 - px - py - pz;
        let (keep, flip) = (pi + pz, px + py);
        let (coh, cross) = (pi - pz, px - py);
        self.for_each_block1(target, 0, move |b, _, _| {
            let o = *b;
            b[0] = o[0] * keep + o[3] * flip;
            b[3] = o[3] * keep + o[0] * flip;
            b[1] = o[1] * coh + o[2] * cross;
            b[2] = o[2] * coh + o[1] * cross;
        });
    }

    pub fn apply_bit_flip_1q_fast(&mut self, target: usize, p: f64) {
        if p <= 0.0 {
            return;
        }
        let q = 1.0 - p;
        self.for_each_block1(target, 0, move |b, _, _| {
            let o = *b;
            *b = [o[0] * q + o[3] * p, o[1] * q + o[2] * p, o[2] * q + o[1] * p, o[3] * q + o[0] * p];
        });
    }

    pub fn apply_phase_flip_1q_fast(&mut self, target: usize, p: f64) {
        if p <= 0.0 {
            return;
        }
        let f = 1.0 - 2.0 * p;
        self.for_each_block1(target, 0, move |b, _, _| {
            b[1] *= f;
            b[2] *= f;
        });
    }

    pub fn apply_bit_phase_flip_1q_fast(&mut self, target: usize, p: f64) {
        if p <= 0.0 {
            return;
        }
        let q = 1.0 - p;
        self.for_each_block1(target, 0, move |b, _, _| {
            let o = *b;
            *b = [o[0] * q + o[3] * p, o[1] * q - o[2] * p, o[2] * q - o[1] * p, o[3] * q + o[0] * p];
        });
    }

    pub fn apply_amplitude_damping_1q_fast(&mut self, target: usize, gamma: f64) {
        if gamma <= 0.0 {
            return;
        }
        let s = (1.0 - gamma).max(0.0).sqrt();
        self.for_each_block1(target, 0, move |b, _, _| {
            b[0] += b[3] * gamma;
            b[3] *= 1.0 - gamma;
            b[1] *= s;
            b[2] *= s;
        });
    }

    pub fn apply_phase_damping_1q_fast(&mut self, target: usize, lambda: f64) {
        if lambda <= 0.0 {
            return;
        }
        let s = (1.0 - lambda).max(0.0).sqrt();
        self.for_each_block1(target, 0, move |b, _, _| {
            b[1] *= s;
            b[2] *= s;
        });
    }

    pub fn apply_depolarizing_2q_fast(&mut self, target0: usize, target1: usize, p: f64) {
        if p <= 0.0 {
            return;
        }
        let alpha = 1.0 - 16.0 * p / 15.0;
        let beta = 4.0 * p / 15.0;
        self.for_each_block2(target0, target1, 0, move |b, _, _| {
            let tr = b[0] + b[5] + b[10] + b[15];
            for e in b.iter_mut() {
                *e *= alpha;
            }
            for i in 0..4 {
                b[i * 5] += tr * beta;
            }
        });
    }

    pub fn apply_kraus_1q(&mut self, target: usize, channel: &KrausChannel1Q) {
        if channel.operators.is_empty() {
            return;
        }
        let ops: Vec<([C; 4], [C; 4])> = channel
            .operators
            .iter()
            .map(|k| (*k, [k[0].conj(), k[2].conj(), k[1].conj(), k[3].conj()]))
            .collect();
        self.for_each_block1(target, 0, move |b, _, _| {
            let o = *b;
            let mut acc = [ZERO; 4];
            for (k, kd) in &ops {
                let t = mul2(&mul2(k, &o), kd);
                for i in 0..4 {
                    acc[i] += t[i];
                }
            }
            *b = acc;
        });
    }

    pub fn apply_kraus_2q(&mut self, target0: usize, target1: usize, channel: &KrausChannel2Q) {
        if channel.operators.is_empty() {
            return;
        }
        let ops: Vec<([C; 16], [C; 16])> = channel.operators.iter().map(|k| (*k, dagger4(k))).collect();
        self.for_each_block2(target0, target1, 0, move |b, _, _| {
            let o = *b;
            let mut acc = [ZERO; 16];
            for (k, kd) in &ops {
                let t = mul4(&mul4(k, &o), kd);
                for i in 0..16 {
                    acc[i] += t[i];
                }
            }
            *b = acc;
        });
    }
}

#[inline(always)]
fn par_rows<F: Fn(usize) + Sync + Send>(count: usize, row_len: usize, task: F) {
    if count * row_len < (1 << 12) {
        (0..count).for_each(task);
    } else {
        let min_len = ((1usize << 12) / row_len.max(1)).max(1);
        (0..count).into_par_iter().with_min_len(min_len).for_each(task);
    }
}

#[inline(always)]
fn mul2(a: &[C; 4], b: &[C; 4]) -> [C; 4] {
    [
        a[0] * b[0] + a[1] * b[2],
        a[0] * b[1] + a[1] * b[3],
        a[2] * b[0] + a[3] * b[2],
        a[2] * b[1] + a[3] * b[3],
    ]
}

#[inline(always)]
fn mul4(a: &[C; 16], b: &[C; 16]) -> [C; 16] {
    let mut out = [ZERO; 16];
    for i in 0..4 {
        for k in 0..4 {
            let aik = a[i * 4 + k];
            if aik == ZERO {
                continue;
            }
            for j in 0..4 {
                out[i * 4 + j] += aik * b[k * 4 + j];
            }
        }
    }
    out
}

#[inline(always)]
fn dagger4(a: &[C; 16]) -> [C; 16] {
    let mut out = [ZERO; 16];
    for i in 0..4 {
        for j in 0..4 {
            out[i * 4 + j] = a[j * 4 + i].conj();
        }
    }
    out
}

impl QuantumState for DensityMatrix {
    fn apply_h(&mut self, target: usize) {
        hgate(self, target);
    }
    fn apply_x(&mut self, target: usize) {
        xgate(self, target);
    }
    fn apply_z(&mut self, target: usize) {
        zgate(self, target);
    }
    fn apply_y(&mut self, target: usize) {
        ygate(self, target);
    }
    fn apply_rx(&mut self, target: usize, theta: f64) {
        rxgate(self, target, theta);
    }
    fn apply_ry(&mut self, target: usize, theta: f64) {
        rygate(self, target, theta);
    }
    fn apply_rz(&mut self, target: usize, theta: f64) {
        rzgate(self, target, theta);
    }
    fn apply_cnot(&mut self, controls: &[usize], target: usize) {
        cnotgate(self, controls, target);
    }
    fn apply_cswap(&mut self, control: usize, targets: &[usize]) {
        cswap_gate(self, control, targets);
    }
    fn apply_cz(&mut self, control: usize, target: usize) {
        czgate(self, control, target);
    }
    fn apply_s(&mut self, target: usize) {
        sgate(self, target);
    }
    fn apply_t(&mut self, target: usize) {
        tgate(self, target);
    }
    fn apply_swap(&mut self, targets: &[usize]) {
        swap_gate(self, targets);
    }
    fn apply_unitary_1q(&mut self, target: usize, matrix: &[Complex<f64>; 4]) {
        self.apply_controlled_unitary_1q(&[], target, matrix);
    }
    fn apply_unitary_2q(&mut self, target0: usize, target1: usize, matrix: &[Complex<f64>; 16]) {
        self.apply_controlled_unitary_2q(&[], target0, target1, matrix);
    }
}
