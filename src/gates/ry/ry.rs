use crate::state_vector::statevector::StateVector;
use num_complex::Complex;

pub fn rygate(sv: &mut StateVector, target: usize, theta: f64) {
    let half_theta = theta * 0.5;
    let cos = Complex::new(half_theta.cos(), 0.0);
    let sin = Complex::new(half_theta.sin(), 0.0);

    sv.apply_unitary_1q_inplace(target, cos, -sin, sin, cos);
}
