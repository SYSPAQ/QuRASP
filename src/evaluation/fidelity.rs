use crate::state_vector::statevector::StateVector;
use num_complex::Complex;

pub fn calculate_fidelity(
    psi: &StateVector,
    phi: &StateVector,
) -> f64 {
    if psi.amplitude.len() != phi.amplitude.len() {
        return 0.0;
    }

    let mut overlap = Complex::new(0.0, 0.0);

    for i in 0..psi.amplitude.len() {
        overlap += phi.amplitude[i].conj() * psi.amplitude[i];
    }

    overlap.norm_sqr()
}

pub fn fidelity(
    psi: &StateVector,
    phi: &StateVector,
) -> bool {
    calculate_fidelity(psi, phi) > 1.0 - 1e-10
}