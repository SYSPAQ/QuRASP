use crate::density_matrix::density_matrix::DensityMatrix;
use rayon::prelude::*;

pub fn czgate(dm: &mut DensityMatrix, control: usize, target: usize) {
    assert!(
        control < dm.n && target < dm.n && control != target,
        "Invalid CZ qubits"
    );
    let dimension = 1usize << dm.n;
    let active_mask = (1usize << control) | (1usize << target);

    dm.data
        .par_chunks_mut(dimension)
        .enumerate()
        .for_each(|(row, row_slice)| {
            let row_active = (row & active_mask) == active_mask;
            for col in 0..dimension {
                let col_active = (col & active_mask) == active_mask;
                if row_active ^ col_active {
                    row_slice[col] = -row_slice[col];
                }
            }
        });
}
