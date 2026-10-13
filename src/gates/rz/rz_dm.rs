use crate::density_matrix::density_matrix::DensityMatrix;
use num_complex::Complex;
use rayon::prelude::*;

pub fn rzgate(dm: &mut DensityMatrix, target: usize, theta: f64) {
    assert!(target < dm.n, "Target qubit out of range");
    let dimension = 1usize << dm.n;
    let mask = 1usize << target;

    let phase_pos = Complex::from_polar(1.0, theta);
    let phase_neg = Complex::from_polar(1.0, -theta);

    dm.data
        .par_chunks_mut(dimension)
        .enumerate()
        .for_each(|(row, row_slice)| {
            let row_bit = (row & mask) != 0;
            for col in 0..dimension {
                let col_bit = (col & mask) != 0;
                if row_bit && !col_bit {
                    row_slice[col] *= phase_pos;
                } else if !row_bit && col_bit {
                    row_slice[col] *= phase_neg;
                }
            }
        });
}
