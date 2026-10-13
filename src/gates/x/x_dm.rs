use crate::density_matrix::density_matrix::DensityMatrix;
use rayon::prelude::*;

pub fn xgate(dm: &mut DensityMatrix, target: usize) {
    assert!(target < dm.n, "Target qubit out of range");
    let dimension = 1usize << dm.n;
    let mask = 1usize << target;

    let data_ptr = dm.data.as_ptr();
    let data_slice = unsafe { std::slice::from_raw_parts(data_ptr, dm.data.len()) };

    dm.scratch
        .par_chunks_mut(dimension)
        .enumerate()
        .for_each(|(row, output_row)| {
            let input_row = row ^ mask;
            let input_start = input_row * dimension;

            for col in 0..dimension {
                let input_col = col ^ mask;
                output_row[col] = data_slice[input_start + input_col];
            }
        });

    std::mem::swap(&mut dm.data, &mut dm.scratch);
}
