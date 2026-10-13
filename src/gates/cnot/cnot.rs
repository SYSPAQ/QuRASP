use crate::state_vector::statevector::{SendPtr, StateVector};
use rayon::prelude::*;

pub fn cnotgate(sv: &mut StateVector, controls: &[usize], target: usize) {
    let pt = sv.physical_qubit(target);
    assert!(pt < sv.n, "Target qubit out of range");
    assert!(
        !controls.is_empty(),
        "CNOT requires at least one control qubit"
    );

    let mut control_mask = 0usize;
    for &c in controls {
        let pc = sv.physical_qubit(c);
        assert!(pc < sv.n && pc != pt, "Invalid control qubit");
        control_mask |= 1usize << pc;
    }

    let size = sv.amplitude.len();
    let pairs = size >> 1;
    if pairs == 0 {
        return;
    }

    let stride = 1usize << pt;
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
                if (i0 & control_mask) == control_mask {
                    let i1 = i0 | stride;
                    let a = *p.add(i0);
                    let b = *p.add(i1);
                    *p.add(i0) = b;
                    *p.add(i1) = a;
                }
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
                if (i0 & control_mask) == control_mask {
                    let i1 = i0 | stride;
                    let a = *p.add(i0);
                    let b = *p.add(i1);
                    *p.add(i0) = b;
                    *p.add(i1) = a;
                }
            }
        }
    });
}
