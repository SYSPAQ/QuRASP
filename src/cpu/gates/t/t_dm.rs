use crate::cpu::density_matrix::density_matrix::DensityMatrix;
use num_complex::Complex;
use std::f64::consts::FRAC_1_SQRT_2;

pub fn tgate(dm: &mut DensityMatrix, target: usize) {
    let p = Complex::new(FRAC_1_SQRT_2, FRAC_1_SQRT_2);
    dm.apply_controlled_unitary_1q(&[], target, &[Complex::new(1.0, 0.0), Complex::new(0.0, 0.0), Complex::new(0.0, 0.0), p]);
}
