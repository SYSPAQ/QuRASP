use crate::state_vector::statevector::{SendPtr, StateVector};
use num_complex::Complex;
use rayon::prelude::*;
use std::f64::consts::FRAC_1_SQRT_2;

pub fn tgate(sv: &mut StateVector, target: usize) {
    let p_target = sv.physical_qubit(target);
    assert!(p_target < sv.n, "Target qubit out of range");

    let size = sv.amplitude.len();
    let pairs = size >> 1;
    if pairs == 0 {
        return;
    }

    let stride = 1usize << p_target;
    let low_mask = stride - 1;
    let high_mask = !low_mask;

    let t_phase = Complex::new(FRAC_1_SQRT_2, FRAC_1_SQRT_2);

    const CHUNK_SIZE: usize = 2048;
    let num_chunks = (pairs + CHUNK_SIZE - 1) / CHUNK_SIZE;
    let ptr = SendPtr(sv.amplitude.as_mut_ptr());

    if pairs < (1 << 10) {
        let p = ptr.get();
        unsafe {
            for k in 0..pairs {
                let i1 = ((k & high_mask) << 1) | (k & low_mask) | stride;
                *p.add(i1) *= t_phase;
            }
        }
        return;
    }

    // Specialized diagonal kernel: touch ONLY the |1> subspace (50% memory bandwidth saved)
    (0..num_chunks).into_par_iter().for_each(move |chunk_idx| {
        let k_start = chunk_idx * CHUNK_SIZE;
        let k_end = (k_start + CHUNK_SIZE).min(pairs);
        let p = ptr.get();
        unsafe {
            for k in k_start..k_end {
                let i1 = ((k & high_mask) << 1) | (k & low_mask) | stride;
                *p.add(i1) *= t_phase;
            }
        }
    });
}
