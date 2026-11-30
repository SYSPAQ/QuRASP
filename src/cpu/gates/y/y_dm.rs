use crate::cpu::density_matrix::density_matrix::DensityMatrix;
use num_complex::Complex;

pub fn ygate(dm: &mut DensityMatrix, target: usize) {
    dm.apply_controlled_unitary_1q(&[], target, &[Complex::new(0.0, 0.0), Complex::new(0.0, -1.0), Complex::new(0.0, 1.0), Complex::new(0.0, 0.0)]);
}
