use crate::state_vector::statevector::{SendPtr, StateVector};
use rayon::prelude::*;

pub fn cswap_gate(sv: &mut StateVector, control: usize, target: &[usize]) {
    assert!(target.len() >= 2, "CSWAP requires 2 targets");
    let pc = sv.physical_qubit(control);
    let p0 = sv.physical_qubit(target[0]);
    let p1 = sv.physical_qubit(target[1]);
    assert!(
        pc < sv.n && p0 < sv.n && p1 < sv.n && pc != p0 && pc != p1 && p0 != p1,
        "Invalid CSWAP qubits"
    );

    let size = sv.amplitude.len();
    if size < 8 {
        return;
    }

    let mut bits = [pc, p0, p1];
    bits.sort_unstable();
    let (b0, b1, b2) = (bits[0], bits[1], bits[2]);

    let s0 = 1usize << b0;
    let s1 = 1usize << b1;
    let s2 = 1usize << b2;

    let mask0 = s0 - 1;
    let mask1 = (s1 - 1) & !mask0;
    let mask2 = (s2 - 1) & !(s1 - 1);
    let mask3 = !(s2 - 1);

    let octs = size >> 3;
    let swap_mask = (1usize << p0) | (1usize << p1);
    let ctrl_mask = 1usize << pc;

    const CHUNK_SIZE: usize = 512;
    let num_chunks = (octs + CHUNK_SIZE - 1) / CHUNK_SIZE;
    let ptr = SendPtr(sv.amplitude.as_mut_ptr());

    let process_oct = move |k: usize, p: *mut num_complex::Complex<f64>| unsafe {
        let base = ((k & mask3) << 3) | ((k & mask2) << 2) | ((k & mask1) << 1) | (k & mask0);
        // Test all 8 basis combinations of (b0, b1, b2)
        for offset_mask in 0..8 {
            let mut i = base;
            if (offset_mask & 1) != 0 {
                i |= s0;
            }
            if (offset_mask & 2) != 0 {
                i |= s1;
            }
            if (offset_mask & 4) != 0 {
                i |= s2;
            }

            // Only swap when control bit is 1, and target bits differ, and i < i ^ swap_mask
            if (i & ctrl_mask) != 0 {
                let bit0 = (i >> p0) & 1;
                let bit1 = (i >> p1) & 1;
                if bit0 == 1 && bit1 == 0 {
                    let j = i ^ swap_mask;
                    let a = *p.add(i);
                    let b = *p.add(j);
                    *p.add(i) = b;
                    *p.add(j) = a;
                }
            }
        }
    };

    if octs < (1 << 10) {
        let p = ptr.get();
        for k in 0..octs {
            process_oct(k, p);
        }
        return;
    }

    (0..num_chunks).into_par_iter().for_each(move |chunk_idx| {
        let k_start = chunk_idx * CHUNK_SIZE;
        let k_end = (k_start + CHUNK_SIZE).min(octs);
        let p = ptr.get();
        for k in k_start..k_end {
            process_oct(k, p);
        }
    });
}

#[cfg(test)]
mod tests {
    use super::cswap_gate;
    use crate::state_vector::statevector::StateVector;

    #[test]
    fn cswap_swaps_110_when_control_is_msb() {
        let mut sv = StateVector::from_basis_states(3, vec![6]); // |110>
        cswap_gate(&mut sv, 2, &[1, 0]);

        assert_eq!(sv.amplitude[6].re, 0.0);
        assert_eq!(sv.amplitude[5].re, 1.0); // |101>
    }

    #[test]
    fn cswap_does_not_swap_when_control_is_zero() {
        let mut sv = StateVector::from_basis_states(3, vec![6]); // |110>, q0 = 0
        cswap_gate(&mut sv, 0, &[1, 2]);

        assert_eq!(sv.amplitude[6].re, 1.0);
    }
}
