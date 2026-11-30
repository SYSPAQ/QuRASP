use crate::backends::sim_backend::sample_indices;
use crate::representation::index_to_bin;
use crate::cpu::state_vector::statevector::StateVector;
use rand::Rng;
use std::collections::BTreeMap;

pub fn measure(sv: &StateVector) -> usize {
    let counts = sample_counts_seeded(sv, 1, rand::thread_rng().r#gen());
    counts.iter().position(|&c| c > 0).unwrap_or(0)
}

pub fn sample_counts(sv: &StateVector, shots: usize) -> Vec<usize> {
    sample_counts_seeded(sv, shots, rand::thread_rng().r#gen())
}

pub fn sample_counts_seeded(sv: &StateVector, shots: usize, seed: u64) -> Vec<usize> {
    let mut sv = sv.clone();
    sv.canonicalize();
    let probs: Vec<f64> = sv.amplitude.iter().map(|a| a.norm_sqr()).collect();
    let mut counts = vec![0usize; probs.len()];
    for (i, c) in sample_indices(&probs, shots, seed) {
        counts[i] = c;
    }
    counts
}

pub fn measure_all_sv(sv: &StateVector, shots: usize) -> BTreeMap<String, usize> {
    let counts = sample_counts(sv, shots);
    counts
        .iter()
        .enumerate()
        .filter(|(_, c)| **c > 0)
        .map(|(i, &c)| (index_to_bin(i, sv.n), c))
        .collect()
}
