use crate::density_matrix::density_matrix::DensityMatrix;
use num_complex::Complex;
use rayon::prelude::*;

pub fn sgate(dm: &mut DensityMatrix, target: usize) {
    assert!(target < dm.n, "Target qubit out of range");
    let dimension = 1usize << dm.n;
    let mask = 1usize << target;

    let i_phase = Complex::new(0.0, 1.0);
    let minus_i_phase = Complex::new(0.0, -1.0);

    dm.data
        .par_chunks_mut(dimension)
        .enumerate()
        .for_each(|(row, row_slice)| {
            let row_bit = (row & mask) != 0;
            for col in 0..dimension {
                let col_bit = (col & mask) != 0;
                if row_bit && !col_bit {
                    row_slice[col] *= i_phase;
                } else if !row_bit && col_bit {
                    row_slice[col] *= minus_i_phase;
                }
            }
        });
}
