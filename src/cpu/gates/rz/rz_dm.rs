use crate::cpu::density_matrix::density_matrix::DensityMatrix;
use num_complex::Complex;

pub fn rzgate(dm: &mut DensityMatrix, target: usize, theta: f64) {
    let p0 = Complex::from_polar(1.0, -theta / 2.0);
    let p1 = Complex::from_polar(1.0, theta / 2.0);
    dm.apply_controlled_unitary_1q(&[], target, &[p0, Complex::new(0.0, 0.0), Complex::new(0.0, 0.0), p1]);
}
