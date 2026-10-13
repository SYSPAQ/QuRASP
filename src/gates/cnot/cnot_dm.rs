use crate::density_matrix::density_matrix::DensityMatrix;
use rayon::prelude::*;

pub fn cnotgate(dm: &mut DensityMatrix, controls: &[usize], target: usize) {
    assert!(target < dm.n, "Target qubit out of range");
    assert!(
        !controls.is_empty(),
        "CNOT requires at least one control qubit"
    );

    let mut control_mask = 0usize;
    for &c in controls {
        assert!(c < dm.n && c != target, "Invalid control qubit");
        control_mask |= 1usize << c;
    }

    let dimension = 1usize << dm.n;
    let target_mask = 1usize << target;

    let data_ptr = dm.data.as_ptr();
    let data_slice = unsafe { std::slice::from_raw_parts(data_ptr, dm.data.len()) };

    dm.scratch
        .par_chunks_mut(dimension)
        .enumerate()
        .for_each(|(row, output_row)| {
            let row_ctrl = (row & control_mask) == control_mask;
            let src_row = if row_ctrl { row ^ target_mask } else { row };
            let src_start = src_row * dimension;

            for col in 0..dimension {
                let col_ctrl = (col & control_mask) == control_mask;
                let src_col = if col_ctrl { col ^ target_mask } else { col };
                output_row[col] = data_slice[src_start + src_col];
            }
        });

    std::mem::swap(&mut dm.data, &mut dm.scratch);
}
