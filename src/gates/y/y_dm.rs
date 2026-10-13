use crate::density_matrix::density_matrix::DensityMatrix;
use num_complex::Complex;
use rayon::prelude::*;

pub fn ygate(dm: &mut DensityMatrix, target: usize) {
    assert!(target < dm.n, "Target qubit out of range");
    let dimension = 1usize << dm.n;
    let mask = 1usize << target;

    let data_ptr = dm.data.as_ptr();
    let data_slice = unsafe { std::slice::from_raw_parts(data_ptr, dm.data.len()) };

    let i_unit = Complex::new(0.0, 1.0);
    let minus_i = Complex::new(0.0, -1.0);

    dm.scratch
        .par_chunks_mut(dimension)
        .enumerate()
        .for_each(|(row, output_row)| {
            let row_bit = (row & mask) != 0;
            let input_row = row ^ mask;
            let row_coeff = if row_bit { i_unit } else { minus_i };
            let input_start = input_row * dimension;

            for col in 0..dimension {
                let col_bit = (col & mask) != 0;
                let input_col = col ^ mask;
                let col_coeff = if col_bit { minus_i } else { i_unit };
                output_row[col] = data_slice[input_start + input_col] * row_coeff * col_coeff;
            }
        });

    std::mem::swap(&mut dm.data, &mut dm.scratch);
}
