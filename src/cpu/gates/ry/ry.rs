use crate::cpu::state_vector::statevector::StateVector;
use num_complex::Complex;

pub fn rygate(sv: &mut StateVector, target: usize, theta: f64) {
    let c = Complex::new((theta / 2.0).cos(), 0.0);
    let s = Complex::new((theta / 2.0).sin(), 0.0);
    sv.apply_unitary_1q_inplace(target, c, -s, s, c);
}
