use crate::cpu::density_matrix::density_matrix::DensityMatrix;
use num_complex::Complex;

pub(crate) fn swap_matrix() -> [Complex<f64>; 16] {
    let mut m = [Complex::new(0.0, 0.0); 16];
    for (r, c) in [(0, 0), (1, 2), (2, 1), (3, 3)] {
        m[r * 4 + c] = Complex::new(1.0, 0.0);
    }
    m
}

pub fn swap_gate(dm: &mut DensityMatrix, targets: &[usize]) {
    assert!(targets.len() >= 2, "SWAP gate requires 2 targets");
    dm.apply_controlled_unitary_2q(&[], targets[0], targets[1], &swap_matrix());
}
