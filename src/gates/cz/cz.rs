use crate::state_vector::statevector::{SendPtr, StateVector};
use rayon::prelude::*;

pub fn czgate(sv: &mut StateVector, control: usize, target: usize) {
    let pc = sv.physical_qubit(control);
    let pt = sv.physical_qubit(target);
    assert!(
        pc < sv.n && pt < sv.n && pc != pt,
        "Invalid CZ control/target"
    );

    let size = sv.amplitude.len();
    let quads = size >> 2;
    if quads == 0 {
        return;
    }

    let (t0, t1) = if pc < pt { (pc, pt) } else { (pt, pc) };
    let s0 = 1usize << t0;
    let s1 = 1usize << t1;

    let mask0 = s0 - 1;
    let mask1 = (s1 - 1) & !mask0;
    let mask2 = !(s1 - 1);

    const CHUNK_SIZE: usize = 1024;
    let num_chunks = (quads + CHUNK_SIZE - 1) / CHUNK_SIZE;
    let ptr = SendPtr(sv.amplitude.as_mut_ptr());

    if quads < (1 << 10) {
        let p = ptr.get();
        unsafe {
            for k in 0..quads {
                let i11 = ((k & mask2) << 2) | ((k & mask1) << 1) | (k & mask0) | s0 | s1;
                *p.add(i11) = -*p.add(i11);
            }
        }
        return;
    }

    // Specialized CZ kernel: touches ONLY the 25% subspace where both bits are 1 (75% DRAM bandwidth saved)
    (0..num_chunks).into_par_iter().for_each(move |chunk_idx| {
        let k_start = chunk_idx * CHUNK_SIZE;
        let k_end = (k_start + CHUNK_SIZE).min(quads);
        let p = ptr.get();
        unsafe {
            for k in k_start..k_end {
                let i11 = ((k & mask2) << 2) | ((k & mask1) << 1) | (k & mask0) | s0 | s1;
                *p.add(i11) = -*p.add(i11);
            }
        }
    });
}
