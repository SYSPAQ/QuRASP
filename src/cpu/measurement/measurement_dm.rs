use crate::backends::sim_backend::sample_indices;
use crate::cpu::density_matrix::density_matrix::DensityMatrix;
use crate::representation::index_to_bin;
use rand::Rng;
use std::collections::BTreeMap;

pub fn measure(dm: &DensityMatrix) -> usize {
    let counts = sample_counts(dm, 1);
    counts.iter().position(|&c| c > 0).unwrap_or(0)
}

pub fn sample_counts(dm: &DensityMatrix, shots: usize) -> Vec<usize> {
    let probs = dm.diagonal_probabilities();
    let mut counts = vec![0usize; probs.len()];
    for (i, c) in sample_indices(&probs, shots, rand::thread_rng().r#gen()) {
        counts[i] = c;
    }
    counts
}

pub fn measure_all_dm(dm: &DensityMatrix, shots: usize) -> BTreeMap<String, usize> {
    sample_counts(dm, shots)
        .iter()
        .enumerate()
        .filter(|(_, c)| **c > 0)
        .map(|(i, &c)| (index_to_bin(i, dm.n), c))
        .collect()
}
