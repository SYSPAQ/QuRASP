use crate::density_matrix::density_matrix::DensityMatrix;
use rayon::prelude::*;

pub fn zgate(dm: &mut DensityMatrix, target: usize) {
    assert!(target < dm.n, "Target qubit out of range");
    let dimension = 1usize << dm.n;
    let mask = 1usize << target;

    dm.data
        .par_chunks_mut(dimension)
        .enumerate()
        .for_each(|(row, row_slice)| {
            let row_bit = (row & mask) != 0;
            for col in 0..dimension {
                let col_bit = (col & mask) != 0;
                if row_bit ^ col_bit {
                    row_slice[col] = -row_slice[col];
                }
            }
        });
}
