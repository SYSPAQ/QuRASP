use crate::density_matrix::density_matrix::DensityMatrix;
use rayon::prelude::*;

pub fn cswap_gate(dm: &mut DensityMatrix, control: usize, target: &[usize]) {
    assert!(target.len() >= 2, "CSWAP requires 2 targets");
    let c = control;
    let t0 = target[0];
    let t1 = target[1];
    assert!(
        c < dm.n && t0 < dm.n && t1 < dm.n && c != t0 && c != t1 && t0 != t1,
        "Invalid CSWAP qubits"
    );

    let dimension = 1usize << dm.n;
    let ctrl_mask = 1usize << c;
    let swap_mask = (1usize << t0) | (1usize << t1);

    let data_ptr = dm.data.as_ptr();
    let data_slice = unsafe { std::slice::from_raw_parts(data_ptr, dm.data.len()) };

    dm.scratch
        .par_chunks_mut(dimension)
        .enumerate()
        .for_each(|(row, output_row)| {
            let row_ctrl = (row & ctrl_mask) != 0;
            let row_b0 = (row >> t0) & 1;
            let row_b1 = (row >> t1) & 1;
            let src_row = if row_ctrl && row_b0 != row_b1 {
                row ^ swap_mask
            } else {
                row
            };
            let src_start = src_row * dimension;

            for col in 0..dimension {
                let col_ctrl = (col & ctrl_mask) != 0;
                let col_b0 = (col >> t0) & 1;
                let col_b1 = (col >> t1) & 1;
                let src_col = if col_ctrl && col_b0 != col_b1 {
                    col ^ swap_mask
                } else {
                    col
                };
                output_row[col] = data_slice[src_start + src_col];
            }
        });

    std::mem::swap(&mut dm.data, &mut dm.scratch);
}
