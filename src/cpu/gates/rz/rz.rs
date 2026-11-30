use crate::cpu::state_vector::statevector::StateVector;
use num_complex::Complex;

pub fn rzgate(sv: &mut StateVector, target: usize, theta: f64) {
    let p0 = Complex::from_polar(1.0, -theta / 2.0);
    let p1 = Complex::from_polar(1.0, theta / 2.0);
    sv.for_each_pair(target, &[], move |a, b| {
        *a *= p0;
        *b *= p1;
    });
}
