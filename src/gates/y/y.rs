use crate::state_vector::statevector::{SendPtr, StateVector};
use num_complex::Complex;
use rayon::prelude::*;

pub fn ygate(sv: &mut StateVector, target: usize) {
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

    const CHUNK_SIZE: usize = 2048;
    let num_chunks = (pairs + CHUNK_SIZE - 1) / CHUNK_SIZE;
    let ptr = SendPtr(sv.amplitude.as_mut_ptr());

    if pairs < (1 << 10) {
        let p = ptr.get();
        unsafe {
            for k in 0..pairs {
                let i0 = ((k & high_mask) << 1) | (k & low_mask);
                let i1 = i0 | stride;
                let a = *p.add(i0);
                let b = *p.add(i1);
                *p.add(i0) = Complex::new(b.im, -b.re);
                *p.add(i1) = Complex::new(-a.im, a.re);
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
                *p.add(i0) = Complex::new(b.im, -b.re);
                *p.add(i1) = Complex::new(-a.im, a.re);
            }
        }
    });
}
