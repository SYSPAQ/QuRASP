use crate::cpu::state_vector::statevector::StateVector;

pub fn swap_gate(sv: &mut StateVector, target: &[usize]) {
    assert!(target.len() >= 2, "SWAP gate requires 2 targets");
    let t0 = target[0];
    let t1 = target[1];
    assert!(t0 < sv.n && t1 < sv.n && t0 != t1, "Invalid SWAP target qubits");

    sv.virtual_swap(t0, t1);
}
