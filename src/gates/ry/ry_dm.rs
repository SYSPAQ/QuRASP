use crate::density_matrix::density_matrix::DensityMatrix;
use num_complex::Complex;
use rayon::prelude::*;

pub fn rygate(dm: &mut DensityMatrix, target: usize, theta: f64) {
    assert!(target < dm.n, "Target qubit out of range");
    let dimension = 1usize << dm.n;
    let mask = 1usize << target;

    let half = theta * 0.5;
    let cos = Complex::new(half.cos(), 0.0);
    let sin = Complex::new(half.sin(), 0.0);

    let data_ptr = dm.data.as_ptr();
    let data_slice = unsafe { std::slice::from_raw_parts(data_ptr, dm.data.len()) };

    dm.scratch
        .par_chunks_mut(dimension)
        .enumerate()
        .for_each(|(row, result_row)| {
            let row_bit = (row & mask) != 0;
            let row_flipped = row ^ mask;
            let (r_same, r_flip) = if row_bit { (cos, sin) } else { (cos, -sin) };

            for col in 0..dimension {
                let col_bit = (col & mask) != 0;
                let col_flipped = col ^ mask;
                let (c_same, c_flip) = if col_bit { (cos, sin) } else { (cos, -sin) };

                let base = row * dimension + col;
                let s_rflip = row_flipped * dimension + col;
                let s_cflip = row * dimension + col_flipped;
                let s_both = row_flipped * dimension + col_flipped;

                result_row[col] = data_slice[base] * r_same * c_same
                    + data_slice[s_rflip] * r_flip * c_same
                    + data_slice[s_cflip] * r_same * c_flip
                    + data_slice[s_both] * r_flip * c_flip;
            }
        });

    std::mem::swap(&mut dm.data, &mut dm.scratch);
}
