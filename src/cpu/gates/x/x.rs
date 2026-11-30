use crate::cpu::state_vector::statevector::StateVector;

pub fn xgate(sv: &mut StateVector, target: usize) {
    sv.for_each_pair(target, &[], |a, b| std::mem::swap(a, b));
}
