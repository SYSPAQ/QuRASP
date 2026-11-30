use crate::cpu::density_matrix::density_matrix::DensityMatrix;
use num_complex::Complex;
use std::f64::consts::FRAC_1_SQRT_2;

pub fn hgate(dm: &mut DensityMatrix, target: usize) {
    let s = Complex::new(FRAC_1_SQRT_2, 0.0);
    dm.apply_controlled_unitary_1q(&[], target, &[s, s, s, -s]);
}
