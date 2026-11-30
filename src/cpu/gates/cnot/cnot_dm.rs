use crate::cpu::density_matrix::density_matrix::DensityMatrix;
use num_complex::Complex;

pub fn cnotgate(dm: &mut DensityMatrix, controls: &[usize], target: usize) {
    assert!(!controls.is_empty(), "CNOT requires at least one control qubit");
    dm.apply_controlled_unitary_1q(controls, target, &[Complex::new(0.0, 0.0), Complex::new(1.0, 0.0), Complex::new(1.0, 0.0), Complex::new(0.0, 0.0)]);
}
