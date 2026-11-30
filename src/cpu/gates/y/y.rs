use crate::cpu::state_vector::statevector::StateVector;
use num_complex::Complex;

pub fn ygate(sv: &mut StateVector, target: usize) {
    let i = Complex::new(0.0, 1.0);
    sv.for_each_pair(target, &[], move |a, b| {
        let (x, y) = (*a, *b);
        *a = -i * y;
        *b = i * x;
    });
}
