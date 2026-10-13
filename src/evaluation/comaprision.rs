use crate::state_vector::statevector::StateVector;

pub fn compare_states(
    psi: &StateVector,
    phi: &StateVector,
    tolerance: f64,
) -> bool {
    if psi.n != phi.n {
        return false;
    }

    if psi.amplitude.len() != phi.amplitude.len() {
        return false;
    }

    for i in 0..psi.amplitude.len() {
        if (psi.amplitude[i] - phi.amplitude[i]).norm()
            > tolerance
        {
            return false;
        }
    }

    true
}