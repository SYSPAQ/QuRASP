use crate::cpu::state_vector::statevector::StateVector;
use num_complex::Complex;

pub fn sgate(sv: &mut StateVector, target: usize) {
    let i = Complex::new(0.0, 1.0);
    sv.for_each_pair(target, &[], move |_, b| *b *= i);
}
