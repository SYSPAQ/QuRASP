use crate::density_matrix::density_matrix::DensityMatrix;
use num_complex::Complex;
use rayon::prelude::*;
use std::f64::consts::FRAC_1_SQRT_2;

pub fn tgate(dm: &mut DensityMatrix, target: usize) {
    assert!(target < dm.n, "Target qubit out of range");
    let dimension = 1usize << dm.n;
    let mask = 1usize << target;

    let t_phase = Complex::new(FRAC_1_SQRT_2, FRAC_1_SQRT_2);
    let t_phase_conj = Complex::new(FRAC_1_SQRT_2, -FRAC_1_SQRT_2);

    dm.data
        .par_chunks_mut(dimension)
        .enumerate()
        .for_each(|(row, row_slice)| {
            let row_bit = (row & mask) != 0;
            for col in 0..dimension {
                let col_bit = (col & mask) != 0;
                if row_bit && !col_bit {
                    row_slice[col] *= t_phase;
                } else if !row_bit && col_bit {
                    row_slice[col] *= t_phase_conj;
                }
            }
        });
}
