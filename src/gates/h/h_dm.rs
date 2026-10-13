use crate::density_matrix::density_matrix::DensityMatrix;
use rayon::prelude::*;
use std::f64::consts::FRAC_1_SQRT_2;

pub fn hgate(dm: &mut DensityMatrix, target: usize) {
    assert!(target < dm.n, "Target qubit out of range");
    let dimension = 1usize << dm.n;
    let mask = 1usize << target;
    let inv_sqrt = FRAC_1_SQRT_2;

    let data_ptr = dm.data.as_ptr();
    let data_slice = unsafe { std::slice::from_raw_parts(data_ptr, dm.data.len()) };

    dm.scratch
        .par_chunks_mut(dimension)
        .enumerate()
        .for_each(|(row, result_row)| {
            let row_bit = (row & mask) != 0;
            let row_flipped = row ^ mask;
            let row_same_coeff = if row_bit { -inv_sqrt } else { inv_sqrt };
            let row_flip_coeff = inv_sqrt;

            for col in 0..dimension {
                let col_bit = (col & mask) != 0;
                let col_flipped = col ^ mask;
                let col_same_coeff = if col_bit { -inv_sqrt } else { inv_sqrt };
                let col_flip_coeff = inv_sqrt;

                let base = row * dimension + col;
                let source_row_flip = row_flipped * dimension + col;
                let source_col_flip = row * dimension + col_flipped;
                let source_both_flip = row_flipped * dimension + col_flipped;

                result_row[col] = data_slice[base] * row_same_coeff * col_same_coeff
                    + data_slice[source_row_flip] * row_flip_coeff * col_same_coeff
                    + data_slice[source_col_flip] * row_same_coeff * col_flip_coeff
                    + data_slice[source_both_flip] * row_flip_coeff * col_flip_coeff;
            }
        });

    std::mem::swap(&mut dm.data, &mut dm.scratch);
}
