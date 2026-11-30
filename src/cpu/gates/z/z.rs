use crate::cpu::state_vector::statevector::StateVector;

pub fn zgate(sv: &mut StateVector, target: usize) {
    sv.for_each_pair(target, &[], |_, b| *b = -*b);
}
