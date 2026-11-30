use crate::cpu::density_matrix::density_matrix::DensityMatrix;
use num_complex::Complex;

pub fn rxgate(dm: &mut DensityMatrix, target: usize, theta: f64) {
    let c = Complex::new((theta / 2.0).cos(), 0.0);
    let s = Complex::new(0.0, -(theta / 2.0).sin());
    dm.apply_controlled_unitary_1q(&[], target, &[c, s, s, c]);
}
