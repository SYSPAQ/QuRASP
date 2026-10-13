use crate::state_vector::statevector::StateVector;
use num_complex::Complex;

pub fn rxgate(sv: &mut StateVector, target: usize, theta: f64) {
    let half_theta = theta * 0.5;
    let cos = Complex::new(half_theta.cos(), 0.0);
    let minus_i_sin = Complex::new(0.0, -half_theta.sin());

    sv.apply_unitary_1q_inplace(target, cos, minus_i_sin, minus_i_sin, cos);
}
