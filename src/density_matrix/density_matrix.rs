use crate::backend::backend::*;
use crate::gates::cnot::cnot_dm::cnotgate;
use crate::gates::cswap::cswap_dm::cswap_gate;
use crate::gates::cz::cz_dm::czgate;
use crate::gates::h::h_dm::hgate;
use crate::gates::rx::rx_dm::rxgate;
use crate::gates::ry::ry_dm::rygate;
use crate::gates::rz::rz_dm::rzgate;
use crate::gates::s::s_dm::sgate;
use crate::gates::swap::swap_dm::swap_gate;
use crate::gates::t::t_dm::tgate;
use crate::gates::x::x_dm::xgate;
use crate::gates::y::y_dm::ygate;
use crate::gates::z::z_dm::zgate;
use crate::noise::channel::{Channel1QKind, Channel2QKind, KrausChannel1Q, KrausChannel2Q};
use crate::state_vector::statevector::*;
use num_complex::Complex;
use rayon::prelude::*;

#[derive(Clone)]
pub struct DensityMatrix {
    pub n: usize,
    pub data: Vec<Complex<f64>>,
    pub scratch: Vec<Complex<f64>>,
}

impl DensityMatrix {
    pub fn new_zero(n: usize) -> Self {
        let size = 1usize << n;
        let dmsize = size * size;
        let mut dm = vec![Complex::new(0.0, 0.0); dmsize];
        let scratch = vec![Complex::new(0.0, 0.0); dmsize];
        if dmsize > 0 {
            dm[0] = Complex::new(1.0, 0.0);
        }
        Self {
            n,
            data: dm,
            scratch,
        }
    }

    pub fn pure_state(sv: &StateVector) -> Self {
        let n = sv.n;
        let size = 1usize << n;
        let dmsize = size * size;
        let mut dm = vec![Complex::new(0.0, 0.0); dmsize];
        let scratch = vec![Complex::new(0.0, 0.0); dmsize];

        for i in 0..size {
            for j in 0..size {
                let idx = i * size + j;
                dm[idx] = sv.amplitude[i] * sv.amplitude[j].conj();
            }
        }
        Self {
            n,
            data: dm,
            scratch,
        }
    }

    pub fn maximally_mixed(n: usize) -> Self {
        let size = 1usize << n;
        let dmsize = size * size;
        let mut dm = vec![Complex::new(0.0, 0.0); dmsize];
        let scratch = vec![Complex::new(0.0, 0.0); dmsize];
        let val = 1.0 / size as f64;
        for i in 0..dmsize {
            if i % (size + 1) == 0 {
                dm[i] = Complex::new(val, 0.0);
            }
        }
        Self {
            n,
            data: dm,
            scratch,
        }
    }

    pub fn partial_trace(dm: &DensityMatrix, x: usize, _q: usize) -> DensityMatrix {
        assert!(dm.n > 0, "Cannot take partial trace of a 0-qubit system");
        assert!(x < dm.n, "Traced qubit index out of range");

        let out_n = dm.n - 1;
        let dim_full = 1usize << dm.n;
        let dim_red = 1usize << out_n;
        let dmsize_red = dim_red * dim_red;

        let low_mask = (1usize << x) - 1;
        let mut new_dm = vec![Complex::new(0.0, 0.0); dmsize_red];
        let scratch = vec![Complex::new(0.0, 0.0); dmsize_red];

        let insert_bit = |val: usize, bit_val: usize| -> usize {
            let high = val & !low_mask;
            let low = val & low_mask;
            (high << 1) | (bit_val << x) | low
        };

        for r in 0..dim_red {
            let r0 = insert_bit(r, 0);
            let r1 = insert_bit(r, 1);
            for c in 0..dim_red {
                let c0 = insert_bit(c, 0);
                let c1 = insert_bit(c, 1);

                let idx0 = r0 * dim_full + c0;
                let idx1 = r1 * dim_full + c1;

                new_dm[r * dim_red + c] = dm.data[idx0] + dm.data[idx1];
            }
        }

        DensityMatrix {
            n: out_n,
            data: new_dm,
            scratch,
        }
    }

    pub fn print_dm(dm: &DensityMatrix) {
        let n = dm.data.len();
        let plen = (n as f64).sqrt() as usize;
        let mut i = 0;
        while i < n {
            for _ in 0..plen {
                print!("{:.6}   ", dm.data[i]);
                i += 1;
            }
            println!();
        }
    }

    pub fn trace(&self) -> Complex<f64> {
        let dim = 1usize << self.n;
        let mut tr = Complex::new(0.0, 0.0);
        for i in 0..dim {
            tr += self.data[i * dim + i];
        }
        tr
    }

    pub fn purity(&self) -> f64 {
        let dim = 1usize << self.n;
        let mut sum = 0.0;
        for i in 0..(dim * dim) {
            sum += self.data[i].norm_sqr();
        }
        sum
    }

    /// Hybrid Noise Dispatcher for 1-Qubit Channels:
    /// Dynamically selects specialized O(4^N) analytical fast-path kernels for canonical noise types,
    /// or falls back to generic CPTP Kraus tensor contraction for custom user-defined operators.
    pub fn apply_noise_1q(&mut self, target: usize, channel: &KrausChannel1Q) {
        match &channel.kind {
            Channel1QKind::Depolarizing { p } => self.apply_depolarizing_1q_fast(target, *p),
            Channel1QKind::BitFlip { p } => self.apply_bit_flip_1q_fast(target, *p),
            Channel1QKind::PhaseFlip { p } => self.apply_phase_flip_1q_fast(target, *p),
            Channel1QKind::BitPhaseFlip { p } => self.apply_bit_phase_flip_1q_fast(target, *p),
            Channel1QKind::AmplitudeDamping { gamma } => {
                self.apply_amplitude_damping_1q_fast(target, *gamma)
            }
            Channel1QKind::PhaseDamping { lambda } => {
                self.apply_phase_damping_1q_fast(target, *lambda)
            }
            Channel1QKind::Generic
            | Channel1QKind::Pauli { .. }
            | Channel1QKind::ThermalRelaxation { .. } => {
                self.apply_kraus_1q(target, channel);
            }
        }
    }

    /// Hybrid Noise Dispatcher for 2-Qubit Channels:
    /// Dynamically selects specialized O(4^N) analytical fast-path kernels for canonical noise types,
    /// or falls back to generic 16-operator Kraus tensor contraction for custom user-defined operators.
    pub fn apply_noise_2q(&mut self, target0: usize, target1: usize, channel: &KrausChannel2Q) {
        match &channel.kind {
            Channel2QKind::Depolarizing { p } => {
                self.apply_depolarizing_2q_fast(target0, target1, *p)
            }
            Channel2QKind::Generic => self.apply_kraus_2q(target0, target1, channel),
        }
    }

    /// Fast analytical 1-qubit depolarizing channel:
    /// \mathcal{E}(\rho) = (1 - 4p/3)\rho + (2p/3)(I_2 \otimes \operatorname{Tr}_t(\rho))
    pub fn apply_depolarizing_1q_fast(&mut self, target: usize, p: f64) {
        if p <= 0.0 {
            return;
        }
        let dimension = 1usize << self.n;
        let mask = 1usize << target;
        let alpha = Complex::new(1.0 - 4.0 * p / 3.0, 0.0);
        let diag_stay = Complex::new(1.0 - 2.0 * p / 3.0, 0.0);
        let diag_cross = Complex::new(2.0 * p / 3.0, 0.0);

        let data_ptr = self.data.as_ptr();
        let data_slice = unsafe { std::slice::from_raw_parts(data_ptr, self.data.len()) };

        self.scratch
            .par_chunks_mut(dimension)
            .enumerate()
            .for_each(|(row, result_row)| {
                let row_bit = (row & mask) != 0;
                let row_partner = row ^ mask;
                let row_offset = row * dimension;
                let partner_offset = row_partner * dimension;

                for col in 0..dimension {
                    let col_bit = (col & mask) != 0;
                    if row_bit == col_bit {
                        let col_partner = col ^ mask;
                        let val_self = data_slice[row_offset + col];
                        let val_partner = data_slice[partner_offset + col_partner];
                        result_row[col] = val_self * diag_stay + val_partner * diag_cross;
                    } else {
                        result_row[col] = data_slice[row_offset + col] * alpha;
                    }
                }
            });

        std::mem::swap(&mut self.data, &mut self.scratch);
    }

    /// Fast analytical 1-qubit bit-flip channel:
    /// \mathcal{E}(\rho) = (1 - p)\rho + p X \rho X
    pub fn apply_bit_flip_1q_fast(&mut self, target: usize, p: f64) {
        if p <= 0.0 {
            return;
        }
        let dimension = 1usize << self.n;
        let mask = 1usize << target;
        let stay = Complex::new(1.0 - p, 0.0);
        let flip = Complex::new(p, 0.0);

        let data_ptr = self.data.as_ptr();
        let data_slice = unsafe { std::slice::from_raw_parts(data_ptr, self.data.len()) };

        self.scratch
            .par_chunks_mut(dimension)
            .enumerate()
            .for_each(|(row, result_row)| {
                let row_partner = row ^ mask;
                let row_offset = row * dimension;
                let partner_offset = row_partner * dimension;

                for col in 0..dimension {
                    let col_partner = col ^ mask;
                    let val_self = data_slice[row_offset + col];
                    let val_partner = data_slice[partner_offset + col_partner];
                    result_row[col] = val_self * stay + val_partner * flip;
                }
            });

        std::mem::swap(&mut self.data, &mut self.scratch);
    }

    /// Fast analytical 1-qubit phase-flip channel:
    /// \mathcal{E}(\rho) = (1 - p)\rho + p Z \rho Z
    pub fn apply_phase_flip_1q_fast(&mut self, target: usize, p: f64) {
        if p <= 0.0 {
            return;
        }
        let dimension = 1usize << self.n;
        let mask = 1usize << target;
        let factor = Complex::new(1.0 - 2.0 * p, 0.0);

        self.data
            .par_chunks_mut(dimension)
            .enumerate()
            .for_each(|(row, row_slice)| {
                let row_bit = (row & mask) != 0;
                for col in 0..dimension {
                    let col_bit = (col & mask) != 0;
                    if row_bit != col_bit {
                        row_slice[col] *= factor;
                    }
                }
            });
    }

    /// Fast analytical 1-qubit bit-phase-flip channel:
    /// \mathcal{E}(\rho) = (1 - p)\rho + p Y \rho Y
    pub fn apply_bit_phase_flip_1q_fast(&mut self, target: usize, p: f64) {
        if p <= 0.0 {
            return;
        }
        let dimension = 1usize << self.n;
        let mask = 1usize << target;
        let stay = Complex::new(1.0 - p, 0.0);
        let flip_diag = Complex::new(p, 0.0);
        let flip_cross = Complex::new(-p, 0.0);

        let data_ptr = self.data.as_ptr();
        let data_slice = unsafe { std::slice::from_raw_parts(data_ptr, self.data.len()) };

        self.scratch
            .par_chunks_mut(dimension)
            .enumerate()
            .for_each(|(row, result_row)| {
                let row_bit = (row & mask) != 0;
                let row_partner = row ^ mask;
                let row_offset = row * dimension;
                let partner_offset = row_partner * dimension;

                for col in 0..dimension {
                    let col_bit = (col & mask) != 0;
                    let col_partner = col ^ mask;
                    let val_self = data_slice[row_offset + col];
                    let val_partner = data_slice[partner_offset + col_partner];
                    if row_bit == col_bit {
                        result_row[col] = val_self * stay + val_partner * flip_diag;
                    } else {
                        result_row[col] = val_self * stay + val_partner * flip_cross;
                    }
                }
            });

        std::mem::swap(&mut self.data, &mut self.scratch);
    }

    /// Fast analytical 1-qubit amplitude damping (T1 relaxation) channel
    pub fn apply_amplitude_damping_1q_fast(&mut self, target: usize, gamma: f64) {
        if gamma <= 0.0 {
            return;
        }
        let dimension = 1usize << self.n;
        let mask = 1usize << target;
        let gamma_c = Complex::new(gamma, 0.0);
        let decay_c = Complex::new(1.0 - gamma, 0.0);
        let cross_c = Complex::new((1.0 - gamma).max(0.0).sqrt(), 0.0);

        let data_ptr = self.data.as_ptr();
        let data_slice = unsafe { std::slice::from_raw_parts(data_ptr, self.data.len()) };

        self.scratch
            .par_chunks_mut(dimension)
            .enumerate()
            .for_each(|(row, result_row)| {
                let row_bit = (row & mask) != 0;
                let row_offset = row * dimension;

                for col in 0..dimension {
                    let col_bit = (col & mask) != 0;
                    match (row_bit, col_bit) {
                        (false, false) => {
                            let r1 = row | mask;
                            let c1 = col | mask;
                            result_row[col] = data_slice[row_offset + col]
                                + data_slice[r1 * dimension + c1] * gamma_c;
                        }
                        (true, true) => {
                            result_row[col] = data_slice[row_offset + col] * decay_c;
                        }
                        _ => {
                            result_row[col] = data_slice[row_offset + col] * cross_c;
                        }
                    }
                }
            });

        std::mem::swap(&mut self.data, &mut self.scratch);
    }

    /// Fast analytical 1-qubit phase damping (T2 pure dephasing) channel
    pub fn apply_phase_damping_1q_fast(&mut self, target: usize, lambda: f64) {
        if lambda <= 0.0 {
            return;
        }
        let dimension = 1usize << self.n;
        let mask = 1usize << target;
        let factor = Complex::new((1.0 - lambda).max(0.0).sqrt(), 0.0);

        self.data
            .par_chunks_mut(dimension)
            .enumerate()
            .for_each(|(row, row_slice)| {
                let row_bit = (row & mask) != 0;
                for col in 0..dimension {
                    let col_bit = (col & mask) != 0;
                    if row_bit != col_bit {
                        row_slice[col] *= factor;
                    }
                }
            });
    }

    /// Fast analytical 2-qubit depolarizing channel:
    /// \mathcal{E}(\rho) = (1 - 16p/15)\rho + (4p/15)(I_4 \otimes \operatorname{Tr}_{t_0, t_1}(\rho))
    /// Runs in a single contiguous memory pass without gathering or multiplying 16 Kraus matrices.
    pub fn apply_depolarizing_2q_fast(&mut self, target0: usize, target1: usize, p: f64) {
        if p <= 0.0 {
            return;
        }
        let dimension = 1usize << self.n;
        let s0 = 1usize << target0;
        let s1 = 1usize << target1;
        let alpha = Complex::new(1.0 - 16.0 * p / 15.0, 0.0);
        let beta = Complex::new(4.0 * p / 15.0, 0.0);

        let data_ptr = self.data.as_ptr();
        let data_slice = unsafe { std::slice::from_raw_parts(data_ptr, self.data.len()) };

        self.scratch
            .par_chunks_mut(dimension)
            .enumerate()
            .for_each(|(row, result_row)| {
                let row_offset = row * dimension;
                for col in 0..dimension {
                    if row == col {
                        let base_r = row & !s0 & !s1;
                        let r00 = base_r;
                        let r01 = base_r | s1;
                        let r10 = base_r | s0;
                        let r11 = base_r | s0 | s1;
                        let s = data_slice[r00 * dimension + r00]
                            + data_slice[r01 * dimension + r01]
                            + data_slice[r10 * dimension + r10]
                            + data_slice[r11 * dimension + r11];
                        result_row[col] = data_slice[row_offset + col] * alpha + s * beta;
                    } else {
                        result_row[col] = data_slice[row_offset + col] * alpha;
                    }
                }
            });

        std::mem::swap(&mut self.data, &mut self.scratch);
    }

    pub fn apply_kraus_1q(&mut self, target: usize, channel: &KrausChannel1Q) {
        if channel.operators.is_empty() {
            return;
        }
        let dimension = 1usize << self.n;
        let mask = 1usize << target;

        let data_ptr = self.data.as_ptr();
        let data_slice = unsafe { std::slice::from_raw_parts(data_ptr, self.data.len()) };

        self.scratch
            .par_chunks_mut(dimension)
            .enumerate()
            .for_each(|(row, result_row)| {
                let row_bit = (row & mask) != 0;
                let row_flipped = row ^ mask;

                for col in 0..dimension {
                    let col_bit = (col & mask) != 0;
                    let col_flipped = col ^ mask;

                    let base = row * dimension + col;
                    let s_rflip = row_flipped * dimension + col;
                    let s_cflip = row * dimension + col_flipped;
                    let s_both = row_flipped * dimension + col_flipped;

                    let d_base = data_slice[base];
                    let d_rflip = data_slice[s_rflip];
                    let d_cflip = data_slice[s_cflip];
                    let d_both = data_slice[s_both];

                    let mut sum = Complex::new(0.0, 0.0);

                    for k in &channel.operators {
                        let u00 = k[0];
                        let u01 = k[1];
                        let u10 = k[2];
                        let u11 = k[3];

                        let (r_same, r_flip) = if row_bit { (u11, u10) } else { (u00, u01) };
                        let (c_same, c_flip) = if col_bit {
                            (u11.conj(), u10.conj())
                        } else {
                            (u00.conj(), u01.conj())
                        };

                        sum += d_base * r_same * c_same
                            + d_rflip * r_flip * c_same
                            + d_cflip * r_same * c_flip
                            + d_both * r_flip * c_flip;
                    }

                    result_row[col] = sum;
                }
            });

        std::mem::swap(&mut self.data, &mut self.scratch);
    }

    pub fn apply_kraus_2q(&mut self, target0: usize, target1: usize, channel: &KrausChannel2Q) {
        if channel.operators.is_empty() {
            return;
        }
        let dimension = 1usize << self.n;
        let t0 = target0;
        let t1 = target1;
        let s0 = 1usize << t0;
        let s1 = 1usize << t1;
        let data_ptr = self.data.as_ptr();
        let data_slice = unsafe { std::slice::from_raw_parts(data_ptr, self.data.len()) };

        self.scratch
            .par_chunks_mut(dimension)
            .enumerate()
            .for_each(|(row, result_row)| {
                let row_b0 = (row >> t0) & 1;
                let row_b1 = (row >> t1) & 1;
                let out_sub_r = row_b0 | (row_b1 << 1);

                let base_r = row & !s0 & !s1;
                let in_rows = [base_r, base_r | s0, base_r | s1, base_r | s0 | s1];

                for col in 0..dimension {
                    let col_b0 = (col >> t0) & 1;
                    let col_b1 = (col >> t1) & 1;
                    let out_sub_c = col_b0 | (col_b1 << 1);

                    let base_c = col & !s0 & !s1;
                    let in_cols = [base_c, base_c | s0, base_c | s1, base_c | s0 | s1];

                    let mut in_data = [Complex::new(0.0, 0.0); 16];
                    for r_sub in 0..4 {
                        for c_sub in 0..4 {
                            in_data[r_sub * 4 + c_sub] =
                                data_slice[in_rows[r_sub] * dimension + in_cols[c_sub]];
                        }
                    }

                    let mut sum = Complex::new(0.0, 0.0);

                    for k in &channel.operators {
                        for r_sub in 0..4 {
                            let u_r = k[out_sub_r * 4 + r_sub];
                            if u_r.re == 0.0 && u_r.im == 0.0 {
                                continue;
                            }
                            for c_sub in 0..4 {
                                let u_c = k[out_sub_c * 4 + c_sub].conj();
                                if u_c.re == 0.0 && u_c.im == 0.0 {
                                    continue;
                                }
                                sum += in_data[r_sub * 4 + c_sub] * u_r * u_c;
                            }
                        }
                    }

                    result_row[col] = sum;
                }
            });

        std::mem::swap(&mut self.data, &mut self.scratch);
    }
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
        // Density matrix: rho' = U rho U†
        let dimension = 1usize << self.n;
        let mask = 1usize << target;
        let u00 = matrix[0];
        let u01 = matrix[1];
        let u10 = matrix[2];
        let u11 = matrix[3];

        let data_ptr = self.data.as_ptr();
        let data_slice = unsafe { std::slice::from_raw_parts(data_ptr, self.data.len()) };

        self.scratch
            .par_chunks_mut(dimension)
            .enumerate()
            .for_each(|(row, result_row)| {
                let row_bit = (row & mask) != 0;
                let row_flipped = row ^ mask;
                let (r_same, r_flip) = if row_bit { (u11, u10) } else { (u00, u01) };

                for col in 0..dimension {
                    let col_bit = (col & mask) != 0;
                    let col_flipped = col ^ mask;
                    let (c_same, c_flip) = if col_bit {
                        (u11.conj(), u10.conj())
                    } else {
                        (u00.conj(), u01.conj())
                    };

                    let base = row * dimension + col;
                    let s_rflip = row_flipped * dimension + col;
                    let s_cflip = row * dimension + col_flipped;
                    let s_both = row_flipped * dimension + col_flipped;

                    result_row[col] = data_slice[base] * r_same * c_same
                        + data_slice[s_rflip] * r_flip * c_same
                        + data_slice[s_cflip] * r_same * c_flip
                        + data_slice[s_both] * r_flip * c_flip;
                }
            });

        std::mem::swap(&mut self.data, &mut self.scratch);
    }
    fn apply_unitary_2q(&mut self, target0: usize, target1: usize, matrix: &[Complex<f64>; 16]) {
        let dimension = 1usize << self.n;
        let t0 = target0;
        let t1 = target1;
        let s0 = 1usize << t0;
        let s1 = 1usize << t1;
        let data_ptr = self.data.as_ptr();
        let data_slice = unsafe { std::slice::from_raw_parts(data_ptr, self.data.len()) };

        self.scratch
            .par_chunks_mut(dimension)
            .enumerate()
            .for_each(|(row, result_row)| {
                let row_b0 = (row >> t0) & 1;
                let row_b1 = (row >> t1) & 1;
                let out_sub_r = row_b0 | (row_b1 << 1);

                let base_r = row & !s0 & !s1;
                let in_rows = [base_r, base_r | s0, base_r | s1, base_r | s0 | s1];

                for col in 0..dimension {
                    let col_b0 = (col >> t0) & 1;
                    let col_b1 = (col >> t1) & 1;
                    let out_sub_c = col_b0 | (col_b1 << 1);

                    let base_c = col & !s0 & !s1;
                    let in_cols = [base_c, base_c | s0, base_c | s1, base_c | s0 | s1];

                    let mut sum = Complex::new(0.0, 0.0);
                    for r_sub in 0..4 {
                        let u_r = matrix[out_sub_r * 4 + r_sub];
                        if u_r.re == 0.0 && u_r.im == 0.0 {
                            continue;
                        }
                        let in_row_offset = in_rows[r_sub] * dimension;

                        for c_sub in 0..4 {
                            let u_c = matrix[out_sub_c * 4 + c_sub].conj();
                            if u_c.re == 0.0 && u_c.im == 0.0 {
                                continue;
                            }
                            sum += data_slice[in_row_offset + in_cols[c_sub]] * u_r * u_c;
                        }
                    }
                    result_row[col] = sum;
                }
            });

        std::mem::swap(&mut self.data, &mut self.scratch);
    }
}
