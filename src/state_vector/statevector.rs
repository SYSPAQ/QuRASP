use crate::backend::backend::*;
use crate::gates::cnot::cnot::cnotgate;
use crate::gates::cswap::cswap::cswap_gate;
use crate::gates::cz::cz::czgate;
use crate::gates::h::h::hgate;
use crate::gates::rx::rx::rxgate;
use crate::gates::ry::ry::rygate;
use crate::gates::rz::rz::rzgate;
use crate::gates::s::s::sgate;
use crate::gates::swap::swap::swap_gate;
use crate::gates::t::t::tgate;
use crate::gates::x::x::xgate;
use crate::gates::y::y::ygate;
use crate::gates::z::z::zgate;
use num_complex::Complex;
use rayon::prelude::*;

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
            amplitude[0] = Complex::new(1.0, 0.0); // |000...0>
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

    /// Physical target from logical qubit
    #[inline(always)]
    pub fn physical_qubit(&self, logical_q: usize) -> usize {
        self.qubit_map[logical_q]
    }

    /// Virtual SWAP: O(1) swap of logical qubit mapping with zero memory movement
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

    /// Canonicalizes the statevector to restore standard qubit ordering if virtual swaps occurred.
    pub fn canonicalize(&mut self) {
        let is_identity = self.qubit_map.iter().enumerate().all(|(i, &p)| i == p);
        if is_identity {
            return;
        }

        let size = self.amplitude.len();
        let mut canonical = vec![Complex::new(0.0, 0.0); size];

        for i in 0..size {
            let mut src_idx = 0usize;
            for logical_q in 0..self.n {
                let bit = (i >> logical_q) & 1;
                let phys_q = self.qubit_map[logical_q];
                src_idx |= bit << phys_q;
            }
            canonical[i] = self.amplitude[src_idx];
        }

        self.amplitude = canonical;
        self.qubit_map = (0..self.n).collect();
        self.inv_map = (0..self.n).collect();
    }

    pub fn norm_sqr(&self) -> f64 {
        self.amplitude.iter().map(|a| a.norm_sqr()).sum()
    }

    pub fn normalize(&mut self) {
        let n_sqr = self.norm_sqr();
        if n_sqr > 1e-30 {
            let inv_norm = 1.0 / n_sqr.sqrt();
            for a in &mut self.amplitude {
                *a = *a * inv_norm;
            }
        }
    }

    /// Compute 1-qubit local reduced density matrix for logical target qubit
    pub fn local_dm_1q(&self, logical_target: usize) -> [Complex<f64>; 4] {
        let target = self.physical_qubit(logical_target);
        let stride = 1usize << target;
        let low_mask = stride - 1;
        let high_mask = !low_mask;
        let pairs = self.amplitude.len() >> 1;

        let mut r00 = 0.0;
        let mut r11 = 0.0;
        let mut r01 = Complex::new(0.0, 0.0);

        for k in 0..pairs {
            let i0 = ((k & high_mask) << 1) | (k & low_mask);
            let i1 = i0 | stride;
            let a0 = self.amplitude[i0];
            let a1 = self.amplitude[i1];
            r00 += a0.norm_sqr();
            r11 += a1.norm_sqr();
            r01 += a0 * a1.conj();
        }

        [
            Complex::new(r00, 0.0),
            r01,
            r01.conj(),
            Complex::new(r11, 0.0),
        ]
    }

    /// Compute 2-qubit local reduced density matrix for logical qubits (logical_q0, logical_q1)
    pub fn local_dm_2q(&self, logical_q0: usize, logical_q1: usize) -> [Complex<f64>; 16] {
        let q0 = self.physical_qubit(logical_q0);
        let q1 = self.physical_qubit(logical_q1);
        let (t0, t1) = if q0 < q1 { (q0, q1) } else { (q1, q0) };
        let s0 = 1usize << t0;
        let s1 = 1usize << t1;
        let mask0 = s0 - 1;
        let mask1 = ((s1 >> 1) - 1) & !mask0;
        let mask2 = !((s1 >> 1) - 1);
        let quads = self.amplitude.len() >> 2;

        let swap = q0 > q1;
        let mut rho = [Complex::new(0.0, 0.0); 16];

        for k in 0..quads {
            let i00 = ((k & mask2) << 2) | ((k & mask1) << 1) | (k & mask0);
            let i01 = i00 | s0;
            let i10 = i00 | s1;
            let i11 = i00 | s0 | s1;

            let (idx00, idx01, idx10, idx11) = if !swap {
                (i00, i01, i10, i11)
            } else {
                (i00, i10, i01, i11)
            };

            let v = [
                self.amplitude[idx00],
                self.amplitude[idx01],
                self.amplitude[idx10],
                self.amplitude[idx11],
            ];

            for r in 0..4 {
                for c in 0..4 {
                    rho[r * 4 + c] += v[r] * v[c].conj();
                }
            }
        }
        rho
    }

    /// In-place high-performance 1-qubit unitary application using bit-inserted parallel chunking
    pub fn apply_unitary_1q_inplace(
        &mut self,
        logical_target: usize,
        u00: Complex<f64>,
        u01: Complex<f64>,
        u10: Complex<f64>,
        u11: Complex<f64>,
    ) {
        let target = self.physical_qubit(logical_target);
        assert!(target < self.n, "Target qubit out of range");

        let size = self.amplitude.len();
        let pairs = size >> 1;
        if pairs == 0 {
            return;
        }

        let stride = 1usize << target;
        let low_mask = stride - 1;
        let high_mask = !low_mask;

        const CHUNK_SIZE: usize = 2048;
        let num_chunks = (pairs + CHUNK_SIZE - 1) / CHUNK_SIZE;
        let ptr = SendPtr(self.amplitude.as_mut_ptr());

        if pairs < (1 << 10) {
            let p = ptr.get();
            unsafe {
                for k in 0..pairs {
                    let i0 = ((k & high_mask) << 1) | (k & low_mask);
                    let i1 = i0 | stride;
                    let a = *p.add(i0);
                    let b = *p.add(i1);
                    *p.add(i0) = u00 * a + u01 * b;
                    *p.add(i1) = u10 * a + u11 * b;
                }
            }
            return;
        }

        (0..num_chunks).into_par_iter().for_each(move |chunk_idx| {
            let k_start = chunk_idx * CHUNK_SIZE;
            let k_end = (k_start + CHUNK_SIZE).min(pairs);
            let p = ptr.get();
            unsafe {
                for k in k_start..k_end {
                    let i0 = ((k & high_mask) << 1) | (k & low_mask);
                    let i1 = i0 | stride;
                    let a = *p.add(i0);
                    let b = *p.add(i1);
                    *p.add(i0) = u00 * a + u01 * b;
                    *p.add(i1) = u10 * a + u11 * b;
                }
            }
        });
    }

    /// In-place high-performance 2-qubit fused unitary application using bit-inserted parallel chunking
    pub fn apply_unitary_2q_inplace(
        &mut self,
        logical_q0: usize,
        logical_q1: usize,
        u: &[Complex<f64>; 16],
    ) {
        let q0 = self.physical_qubit(logical_q0);
        let q1 = self.physical_qubit(logical_q1);
        assert!(
            q0 < self.n && q1 < self.n && q0 != q1,
            "Invalid 2-qubit targets"
        );

        let size = self.amplitude.len();
        let quads = size >> 2;
        if quads == 0 {
            return;
        }

        let (t0, t1) = if q0 < q1 { (q0, q1) } else { (q1, q0) };
        let s0 = 1usize << t0;
        let s1 = 1usize << t1;

        let mask0 = s0 - 1;
        let mask1 = ((s1 >> 1) - 1) & !mask0;
        let mask2 = !((s1 >> 1) - 1);

        // Pre-extract matrix elements
        let swap_targets = q0 > q1;
        let ptr = SendPtr(self.amplitude.as_mut_ptr());
        let matrix = *u;

        const CHUNK_SIZE: usize = 1024;
        let num_chunks = (quads + CHUNK_SIZE - 1) / CHUNK_SIZE;

        if quads < (1 << 10) {
            let p = ptr.get();
            unsafe {
                for k in 0..quads {
                    let i00 = ((k & mask2) << 2) | ((k & mask1) << 1) | (k & mask0);
                    let i01 = i00 | s0;
                    let i10 = i00 | s1;
                    let i11 = i00 | s0 | s1;

                    let (idx00, idx01, idx10, idx11) = if !swap_targets {
                        (i00, i01, i10, i11)
                    } else {
                        (i00, i10, i01, i11)
                    };

                    let v0 = *p.add(idx00);
                    let v1 = *p.add(idx01);
                    let v2 = *p.add(idx10);
                    let v3 = *p.add(idx11);

                    let out0 = matrix[0] * v0 + matrix[1] * v1 + matrix[2] * v2 + matrix[3] * v3;
                    let out1 = matrix[4] * v0 + matrix[5] * v1 + matrix[6] * v2 + matrix[7] * v3;
                    let out2 = matrix[8] * v0 + matrix[9] * v1 + matrix[10] * v2 + matrix[11] * v3;
                    let out3 =
                        matrix[12] * v0 + matrix[13] * v1 + matrix[14] * v2 + matrix[15] * v3;

                    *p.add(idx00) = out0;
                    *p.add(idx01) = out1;
                    *p.add(idx10) = out2;
                    *p.add(idx11) = out3;
                }
            }
            return;
        }

        (0..num_chunks).into_par_iter().for_each(move |chunk_idx| {
            let k_start = chunk_idx * CHUNK_SIZE;
            let k_end = (k_start + CHUNK_SIZE).min(quads);
            let p = ptr.get();

            unsafe {
                for k in k_start..k_end {
                    let i00 = ((k & mask2) << 2) | ((k & mask1) << 1) | (k & mask0);
                    let i01 = i00 | s0;
                    let i10 = i00 | s1;
                    let i11 = i00 | s0 | s1;

                    let (idx00, idx01, idx10, idx11) = if !swap_targets {
                        (i00, i01, i10, i11)
                    } else {
                        (i00, i10, i01, i11)
                    };

                    let v0 = *p.add(idx00);
                    let v1 = *p.add(idx01);
                    let v2 = *p.add(idx10);
                    let v3 = *p.add(idx11);

                    let out0 = matrix[0] * v0 + matrix[1] * v1 + matrix[2] * v2 + matrix[3] * v3;
                    let out1 = matrix[4] * v0 + matrix[5] * v1 + matrix[6] * v2 + matrix[7] * v3;
                    let out2 = matrix[8] * v0 + matrix[9] * v1 + matrix[10] * v2 + matrix[11] * v3;
                    let out3 =
                        matrix[12] * v0 + matrix[13] * v1 + matrix[14] * v2 + matrix[15] * v3;

                    *p.add(idx00) = out0;
                    *p.add(idx01) = out1;
                    *p.add(idx10) = out2;
                    *p.add(idx11) = out3;
                }
            }
        });
    }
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
