use num_complex::Complex;
use rayon::prelude::*;
use crate::cpu::backend::backend::*;
use crate::cpu::gates::cnot::cnot::cnotgate;
use crate::cpu::gates::cswap::cswap::cswap_gate;
use crate::cpu::gates::cz::cz::czgate;
use crate::cpu::gates::h::h::hgate;
use crate::cpu::gates::rx::rx::rxgate;
use crate::cpu::gates::ry::ry::rygate;
use crate::cpu::gates::rz::rz::rzgate;
use crate::cpu::gates::x::x::xgate;
use crate::cpu::gates::y::y::ygate;
use crate::cpu::gates::z::z::zgate;
use crate::cpu::gates::s::s::sgate;
use crate::cpu::gates::t::t::tgate;
use crate::cpu::gates::swap::swap::swap_gate;

#[derive(Clone)]
pub struct StateVector {
    pub n: usize,
    pub amplitude: Vec<Complex<f64>>,
    pub qubit_map: Vec<usize>,
    pub inv_map: Vec<usize>,
}

pub struct Ket {
    pub amplitude: Vec<Complex<f64>>,
}

pub struct Bra {
    pub amplitude: Vec<Complex<f64>>,
}

#[derive(Copy, Clone)]
pub struct SendPtr(pub *mut Complex<f64>);
unsafe impl Send for SendPtr {}
unsafe impl Sync for SendPtr {}

impl SendPtr {
    #[inline(always)]
    pub fn get(self) -> *mut Complex<f64> {
        self.0
    }
}

impl StateVector {
    pub fn new_zero(n: usize) -> Self {
        let size = 1usize << n;
        let mut amplitude = vec![Complex::new(0.0, 0.0); size];
        if size > 0 {
            amplitude[0] = Complex::new(1.0, 0.0);
        }
        let qubit_map = (0..n).collect();
        let inv_map = (0..n).collect();
        StateVector {
            n,
            amplitude,
            qubit_map,
            inv_map,
        }
    }

    pub fn from_basis_states(n: usize, states: Vec<usize>) -> Self {
        let size = 1usize << n;
        let mut amplitude = vec![Complex::new(0.0, 0.0); size];
        let k = states.len();
        if k > 0 {
            let amp_val = 1.0 / (k as f64).sqrt();
            for idx in states {
                if idx < size {
                    amplitude[idx] = Complex::new(amp_val, 0.0);
                }
            }
        }
        let qubit_map = (0..n).collect();
        let inv_map = (0..n).collect();
        StateVector {
            n,
            amplitude,
            qubit_map,
            inv_map,
        }
    }

    pub fn bin_to_int(bin: &str) -> usize {
        let mut res = 0;
        for c in bin.chars() {
            res = (res << 1) | (c as usize - '0' as usize);
        }
        res
    }

    pub fn ket(&mut self) -> Ket {
        self.canonicalize();
        Ket {
            amplitude: self.amplitude.clone(),
        }
    }

    pub fn bra(&mut self) -> Bra {
        self.canonicalize();
        Bra {
            amplitude: self.amplitude.iter().map(|x| x.conj()).collect(),
        }
    }

    #[inline(always)]
    pub fn physical_qubit(&self, logical_q: usize) -> usize {
        self.qubit_map[logical_q]
    }

    #[inline(always)]
    pub fn virtual_swap(&mut self, q0: usize, q1: usize) {
        if q0 == q1 {
            return;
        }
        let p0 = self.qubit_map[q0];
        let p1 = self.qubit_map[q1];
        self.qubit_map.swap(q0, q1);
        self.inv_map[p0] = q1;
        self.inv_map[p1] = q0;
    }

    pub fn canonicalize(&mut self) {
        let is_identity = self.qubit_map.iter().enumerate().all(|(i, &p)| i == p);
        if is_identity {
            return;
        }
        let map = self.qubit_map.clone();
        let src = &self.amplitude;
        let src_index = |i: usize| {
            let mut s = 0usize;
            for (logical_q, &phys_q) in map.iter().enumerate() {
                s |= ((i >> logical_q) & 1) << phys_q;
            }
            s
        };
        let canonical: Vec<Complex<f64>> = if src.len() >= PAR_MIN_LEN {
            (0..src.len()).into_par_iter().map(|i| src[src_index(i)]).collect()
        } else {
            (0..src.len()).map(|i| src[src_index(i)]).collect()
        };
        self.amplitude = canonical;
        self.qubit_map = (0..self.n).collect();
        self.inv_map = (0..self.n).collect();
    }

    pub fn norm_sqr(&self) -> f64 {
        if self.amplitude.len() >= PAR_MIN_LEN {
            self.amplitude.par_iter().map(|a| a.norm_sqr()).sum()
        } else {
            self.amplitude.iter().map(|a| a.norm_sqr()).sum()
        }
    }

    pub fn normalize(&mut self) {
        let n_sqr = self.norm_sqr();
        if n_sqr > 1e-30 {
            let inv_norm = 1.0 / n_sqr.sqrt();
            if self.amplitude.len() >= PAR_MIN_LEN {
                self.amplitude.par_iter_mut().for_each(|a| *a *= inv_norm);
            } else {
                self.amplitude.iter_mut().for_each(|a| *a *= inv_norm);
            }
        }
    }

    #[inline]
    pub fn logical_amplitude(&self, index: usize) -> Complex<f64> {
        let mut physical = 0usize;
        for (logical_q, &phys_q) in self.qubit_map.iter().enumerate() {
            physical |= ((index >> logical_q) & 1) << phys_q;
        }
        self.amplitude[physical]
    }

    pub fn fidelity(&self, other: &StateVector) -> f64 {
        assert_eq!(
            self.n, other.n,
            "fidelity: states have different numbers of qubits ({} vs {})",
            self.n, other.n
        );
        let is_identity =
            |sv: &StateVector| sv.qubit_map.iter().enumerate().all(|(i, &p)| i == p);
        let overlap: Complex<f64> = if is_identity(self) && is_identity(other) {
            other
                .amplitude
                .iter()
                .zip(&self.amplitude)
                .map(|(b, a)| b.conj() * *a)
                .sum()
        } else {
            (0..self.amplitude.len())
                .map(|i| other.logical_amplitude(i).conj() * self.logical_amplitude(i))
                .sum()
        };
        overlap.norm_sqr()
    }

    pub fn bloch_vector(&self, logical_q: usize) -> crate::representation::bloch::BlochVector {
        let s = 1usize << self.physical_qubit(logical_q);
        let a = &self.amplitude;
        let term = |i: usize| -> (f64, f64, Complex<f64>) {
            if i & s != 0 {
                return (0.0, 0.0, Complex::new(0.0, 0.0));
            }
            let (a0, a1) = (a[i], a[i | s]);
            (a0.norm_sqr(), a1.norm_sqr(), a0 * a1.conj())
        };
        let add = |x: (f64, f64, Complex<f64>), y: (f64, f64, Complex<f64>)| (x.0 + y.0, x.1 + y.1, x.2 + y.2);
        let zero = (0.0, 0.0, Complex::new(0.0, 0.0));
        let (r00, r11, r01) = if a.len() >= PAR_MIN_LEN {
            (0..a.len()).into_par_iter().map(term).reduce(|| zero, add)
        } else {
            (0..a.len()).map(term).fold(zero, add)
        };
        crate::representation::bloch::BlochVector::from_rho(r00, r11, r01)
    }

    pub fn prob_one(&self, logical_q: usize) -> f64 {
        let mask = 1usize << self.physical_qubit(logical_q);
        let f = |(i, a): (usize, &Complex<f64>)| if i & mask != 0 { a.norm_sqr() } else { 0.0 };
        if self.amplitude.len() >= PAR_MIN_LEN {
            self.amplitude.par_iter().enumerate().map(f).sum()
        } else {
            self.amplitude.iter().enumerate().map(f).sum()
        }
    }

    pub fn collapse(&mut self, logical_q: usize, bit: usize, prob: f64) {
        let scale = if prob > 1e-300 { 1.0 / prob.sqrt() } else { 0.0 };
        let zero = Complex::new(0.0, 0.0);
        if bit == 0 {
            self.for_each_pair(logical_q, &[], move |a, b| {
                *a *= scale;
                *b = zero;
            });
        } else {
            self.for_each_pair(logical_q, &[], move |a, b| {
                *a = zero;
                *b *= scale;
            });
        }
    }

    pub fn local_dm_1q(&self, logical_target: usize) -> [Complex<f64>; 4] {
        let target = self.physical_qubit(logical_target);
        let stride = 1usize << target;
        let low_mask = stride - 1;
        let pairs = self.amplitude.len() >> 1;
        let amp = &self.amplitude;
        let zero = (0.0, 0.0, Complex::new(0.0, 0.0));
        let body = |k: usize| {
            let i0 = ((k & !low_mask) << 1) | (k & low_mask);
            let a0 = amp[i0];
            let a1 = amp[i0 | stride];
            (a0.norm_sqr(), a1.norm_sqr(), a0 * a1.conj())
        };
        let add = |x: (f64, f64, Complex<f64>), y: (f64, f64, Complex<f64>)| (x.0 + y.0, x.1 + y.1, x.2 + y.2);
        let (r00, r11, r01) = if pairs >= PAR_MIN_LEN {
            (0..pairs).into_par_iter().map(body).reduce(|| zero, add)
        } else {
            (0..pairs).map(body).fold(zero, add)
        };
        [Complex::new(r00, 0.0), r01, r01.conj(), Complex::new(r11, 0.0)]
    }

    pub fn local_dm_2q(&self, logical_q0: usize, logical_q1: usize) -> [Complex<f64>; 16] {
        let (p0, p1) = (self.physical_qubit(logical_q0), self.physical_qubit(logical_q1));
        let quads = self.amplitude.len() >> 2;
        let amp = &self.amplitude;
        let body = |k: usize| {
            let base = insert_two_zero_bits(k, p0.min(p1), p0.max(p1));
            let v = [
                amp[base],
                amp[base | (1 << p0)],
                amp[base | (1 << p1)],
                amp[base | (1 << p0) | (1 << p1)],
            ];
            let mut rho = [Complex::new(0.0, 0.0); 16];
            for r in 0..4 {
                for c in 0..4 {
                    rho[r * 4 + c] = v[r] * v[c].conj();
                }
            }
            rho
        };
        let add = |mut x: [Complex<f64>; 16], y: [Complex<f64>; 16]| {
            for i in 0..16 {
                x[i] += y[i];
            }
            x
        };
        let zero = [Complex::new(0.0, 0.0); 16];
        if quads >= PAR_MIN_LEN {
            (0..quads).into_par_iter().map(body).reduce(|| zero, add)
        } else {
            (0..quads).map(body).fold(zero, add)
        }
    }

    #[inline(always)]
    pub fn for_each_pair<F>(&mut self, logical_target: usize, logical_controls: &[usize], f: F)
    where
        F: Fn(&mut Complex<f64>, &mut Complex<f64>) + Sync + Send,
    {
        let t = self.physical_qubit(logical_target);
        assert!(t < self.n, "Target qubit out of range");
        let mut ctrl_mask = 0usize;
        for &c in logical_controls {
            let pc = self.physical_qubit(c);
            assert!(pc < self.n && pc != t, "Invalid control qubit");
            ctrl_mask |= 1usize << pc;
        }
        let pairs = self.amplitude.len() >> 1;
        if pairs == 0 {
            return;
        }
        let stride = 1usize << t;
        let low = stride - 1;
        let ptr = SendPtr(self.amplitude.as_mut_ptr());
        let run = move |k0: usize, k1: usize| {
            let p = ptr.get();
            for k in k0..k1 {
                let i0 = ((k & !low) << 1) | (k & low);
                if i0 & ctrl_mask == ctrl_mask {
                    unsafe { f(&mut *p.add(i0), &mut *p.add(i0 | stride)) };
                }
            }
        };
        par_ranges(pairs, run);
    }

    #[inline(always)]
    pub fn for_each_quad<F>(&mut self, logical_q0: usize, logical_q1: usize, logical_controls: &[usize], f: F)
    where
        F: Fn(&mut [Complex<f64>; 4]) + Sync + Send,
    {
        let p0 = self.physical_qubit(logical_q0);
        let p1 = self.physical_qubit(logical_q1);
        assert!(p0 < self.n && p1 < self.n && p0 != p1, "Invalid 2-qubit targets");
        let mut ctrl_mask = 0usize;
        for &c in logical_controls {
            let pc = self.physical_qubit(c);
            assert!(pc < self.n && pc != p0 && pc != p1, "Invalid control qubit");
            ctrl_mask |= 1usize << pc;
        }
        let quads = self.amplitude.len() >> 2;
        if quads == 0 {
            return;
        }
        let (lo, hi) = (p0.min(p1), p0.max(p1));
        let (s0, s1) = (1usize << p0, 1usize << p1);
        let ptr = SendPtr(self.amplitude.as_mut_ptr());
        let run = move |k0: usize, k1: usize| {
            let p = ptr.get();
            for k in k0..k1 {
                let base = insert_two_zero_bits(k, lo, hi);
                if base & ctrl_mask != ctrl_mask {
                    continue;
                }
                let idx = [base, base | s0, base | s1, base | s0 | s1];

                unsafe {
                    let mut v = [*p.add(idx[0]), *p.add(idx[1]), *p.add(idx[2]), *p.add(idx[3])];
                    f(&mut v);
                    for j in 0..4 {
                        *p.add(idx[j]) = v[j];
                    }
                }
            }
        };
        par_ranges(quads, run);
    }

    pub fn apply_unitary_1q_inplace(
        &mut self,
        logical_target: usize,
        u00: Complex<f64>,
        u01: Complex<f64>,
        u10: Complex<f64>,
        u11: Complex<f64>,
    ) {
        self.apply_controlled_unitary_1q(&[], logical_target, &[u00, u01, u10, u11]);
    }

    pub fn apply_controlled_unitary_1q(&mut self, controls: &[usize], logical_target: usize, u: &[Complex<f64>; 4]) {
        let [u00, u01, u10, u11] = *u;
        self.for_each_pair(logical_target, controls, move |a, b| {
            let (x, y) = (*a, *b);
            *a = u00 * x + u01 * y;
            *b = u10 * x + u11 * y;
        });
    }

    pub fn apply_unitary_2q_inplace(&mut self, logical_q0: usize, logical_q1: usize, u: &[Complex<f64>; 16]) {
        let m = *u;
        self.for_each_quad(logical_q0, logical_q1, &[], move |v| {
            let x = *v;
            for r in 0..4 {
                v[r] = m[r * 4] * x[0] + m[r * 4 + 1] * x[1] + m[r * 4 + 2] * x[2] + m[r * 4 + 3] * x[3];
            }
        });
    }
}

pub const MAX_DENSE_QUBITS: usize = 5;

impl StateVector {
    pub fn apply_dense(&mut self, logical: &[usize], u: &[Complex<f64>]) {
        assert_eq!(u.len(), 1 << (2 * logical.len()), "matrix size does not match the qubit count");
        match logical.len() {
            1 => self.apply_controlled_unitary_1q(&[], logical[0], &[u[0], u[1], u[2], u[3]]),
            2 => self.apply_unitary_2q_inplace(logical[0], logical[1], u.try_into().unwrap()),
            3 => self.dense_k::<3, 8>(logical, u),
            4 => self.dense_k::<4, 16>(logical, u),
            5 => self.dense_k::<5, 32>(logical, u),
            k => panic!("apply_dense: {k} qubits (at most {MAX_DENSE_QUBITS})"),
        }
    }

    pub(crate) fn dense_k<const K: usize, const D: usize>(&mut self, logical: &[usize], u: &[Complex<f64>]) {
        debug_assert_eq!(1 << K, D);
        let mut phys = [0usize; K];
        for (b, &q) in logical.iter().enumerate() {
            phys[b] = self.physical_qubit(q);
            assert!(phys[b] < self.n, "qubit out of range");
        }
        let mut sorted = phys;
        sorted.sort_unstable();
        assert!(sorted.windows(2).all(|w| w[0] != w[1]), "apply_dense: repeated qubit");
        let mut off = [0usize; D];
        for (j, o) in off.iter_mut().enumerate() {
            for (b, &p) in phys.iter().enumerate() {
                *o |= (j >> b & 1) << p;
            }
        }

        let mut mr = [[0.0f64; D]; D];
        let mut mi = [[0.0f64; D]; D];
        for r in 0..D {
            for c in 0..D {
                mr[c][r] = u[r * D + c].re;
                mi[c][r] = u[r * D + c].im;
            }
        }
        let groups = self.amplitude.len() >> K;
        let ptr = SendPtr(self.amplitude.as_mut_ptr());
        let run = move |k0: usize, k1: usize| {
            let p = ptr.get();
            let (mr, mi) = (&mr, &mi);
            for k in k0..k1 {
                let mut base = k;
                for &s in &sorted {
                    base = ((base >> s) << (s + 1)) | (base & ((1usize << s) - 1));
                }
                let mut vr = [0.0f64; D];
                let mut vi = [0.0f64; D];
                for j in 0..D {
                    let a = unsafe { *p.add(base + off[j]) };
                    vr[j] = a.re;
                    vi[j] = a.im;
                }
                let (mut or, mut oi) = ([0.0f64; D], [0.0f64; D]);
                matvec::<D>(mr, mi, &vr, &vi, &mut or, &mut oi);
                for j in 0..D {
                    unsafe { *p.add(base + off[j]) = Complex::new(or[j], oi[j]) };
                }
            }
        };
        par_ranges(groups, run);
    }
}

#[inline(never)]
fn matvec<const D: usize>(mr: &[[f64; D]; D], mi: &[[f64; D]; D], vr: &[f64; D], vi: &[f64; D], or: &mut [f64; D], oi: &mut [f64; D]) {
    if D <= 8 {
        for c in 0..D {
            let (xr, xi) = (vr[c], vi[c]);
            for r in 0..D {
                or[r] += mr[c][r] * xr - mi[c][r] * xi;
                oi[r] += mr[c][r] * xi + mi[c][r] * xr;
            }
        }
    } else {
        for c in 0..D {
            let (xr, xi, nxi) = (vr[c], vi[c], -vi[c]);
            let (cr, ci) = (&mr[c], &mi[c]);
            for r in 0..D {
                or[r] = cr[r].mul_add(xr, ci[r].mul_add(nxi, or[r]));
            }
            for r in 0..D {
                oi[r] = cr[r].mul_add(xi, ci[r].mul_add(xr, oi[r]));
            }
        }
    }
}

pub(crate) const PAR_MIN_LEN: usize = 1 << 12;
const CHUNK_SIZE: usize = 2048;

#[inline(always)]
pub(crate) fn par_ranges<F: Fn(usize, usize) + Sync + Send>(len: usize, f: F) {
    if len < (1 << 10) {
        f(0, len);
        return;
    }
    let chunks = len.div_ceil(CHUNK_SIZE);
    (0..chunks).into_par_iter().for_each(|ci| {
        let s = ci * CHUNK_SIZE;
        f(s, (s + CHUNK_SIZE).min(len));
    });
}

#[inline(always)]
pub(crate) fn insert_two_zero_bits(k: usize, lo: usize, hi: usize) -> usize {
    let lo_mask = (1usize << lo) - 1;
    let x = ((k & !lo_mask) << 1) | (k & lo_mask);
    let hi_mask = (1usize << hi) - 1;
    ((x & !hi_mask) << 1) | (x & hi_mask)
}

impl QuantumState for StateVector {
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
        self.apply_unitary_1q_inplace(target, matrix[0], matrix[1], matrix[2], matrix[3]);
    }
    fn apply_unitary_2q(&mut self, target0: usize, target1: usize, matrix: &[Complex<f64>; 16]) {
        self.apply_unitary_2q_inplace(target0, target1, matrix);
    }
}
