use crate::cpu::density_matrix::density_matrix::DensityMatrix;
use num_complex::Complex;

pub fn rygate(dm: &mut DensityMatrix, target: usize, theta: f64) {
    let c = Complex::new((theta / 2.0).cos(), 0.0);
    let s = Complex::new((theta / 2.0).sin(), 0.0);
    dm.apply_controlled_unitary_1q(&[], target, &[c, -s, s, c]);
}
