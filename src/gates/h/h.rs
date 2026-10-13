use crate::state_vector::statevector::StateVector;
use num_complex::Complex;
use std::f64::consts::FRAC_1_SQRT_2;

pub fn hgate(sv: &mut StateVector, target: usize) {
    let inv_sqrt = Complex::new(FRAC_1_SQRT_2, 0.0);
    sv.apply_unitary_1q_inplace(target, inv_sqrt, inv_sqrt, inv_sqrt, -inv_sqrt);
}
