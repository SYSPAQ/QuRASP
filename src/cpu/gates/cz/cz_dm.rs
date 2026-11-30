use crate::cpu::density_matrix::density_matrix::DensityMatrix;
use num_complex::Complex;

pub fn czgate(dm: &mut DensityMatrix, control: usize, target: usize) {
    dm.apply_controlled_unitary_1q(&[control], target, &[Complex::new(1.0, 0.0), Complex::new(0.0, 0.0), Complex::new(0.0, 0.0), Complex::new(-1.0, 0.0)]);
}
