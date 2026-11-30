use crate::cpu::state_vector::statevector::StateVector;

pub fn czgate(sv: &mut StateVector, control: usize, target: usize) {
    sv.for_each_pair(target, &[control], |_, b| *b = -*b);
}
