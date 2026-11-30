use crate::cpu::state_vector::statevector::StateVector;

pub fn cnotgate(sv: &mut StateVector, controls: &[usize], target: usize) {
    assert!(!controls.is_empty(), "CNOT requires at least one control qubit");
    sv.for_each_pair(target, controls, |a, b| std::mem::swap(a, b));
}
