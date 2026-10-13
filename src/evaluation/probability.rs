use crate::state_vector::statevector::StateVector;

pub fn probability(
    sv: &StateVector,
    state: usize,
) -> f64 {
    if state >= sv.amplitude.len() {
        return 0.0;
    }

    sv.amplitude[state].norm_sqr()
}

pub fn probabilities(
    sv: &StateVector,
) -> Vec<f64> {
    sv.amplitude
        .iter()
        .map(|amp| amp.norm_sqr())
        .collect()
}