use crate::cpu::state_vector::statevector::StateVector;
use num_complex::Complex;
use std::f64::consts::FRAC_1_SQRT_2;

pub fn tgate(sv: &mut StateVector, target: usize) {
    let phase = Complex::new(FRAC_1_SQRT_2, FRAC_1_SQRT_2);
    sv.for_each_pair(target, &[], move |_, b| *b *= phase);
}
