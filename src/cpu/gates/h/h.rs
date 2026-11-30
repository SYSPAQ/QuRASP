use crate::cpu::state_vector::statevector::StateVector;
use std::f64::consts::FRAC_1_SQRT_2;

pub fn hgate(sv: &mut StateVector, target: usize) {
    sv.for_each_pair(target, &[], |a, b| {
        let (x, y) = (*a, *b);
        *a = (x + y) * FRAC_1_SQRT_2;
        *b = (x - y) * FRAC_1_SQRT_2;
    });
}
