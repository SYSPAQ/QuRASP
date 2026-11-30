use crate::cpu::density_matrix::density_matrix::DensityMatrix;
use crate::cpu::gates::swap::swap_dm::swap_matrix;

pub fn cswap_gate(dm: &mut DensityMatrix, control: usize, targets: &[usize]) {
    assert!(targets.len() >= 2, "CSWAP requires 2 targets");
    dm.apply_controlled_unitary_2q(&[control], targets[0], targets[1], &swap_matrix());
}
