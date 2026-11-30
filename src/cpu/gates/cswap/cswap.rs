use crate::cpu::state_vector::statevector::StateVector;

pub fn cswap_gate(sv: &mut StateVector, control: usize, targets: &[usize]) {
    assert!(targets.len() >= 2, "CSWAP requires 2 targets");

    sv.for_each_quad(targets[0], targets[1], &[control], |v| v.swap(1, 2));
}

#[cfg(test)]
mod tests {
    use super::cswap_gate;
    use crate::cpu::state_vector::statevector::StateVector;

    #[test]
    fn cswap_swaps_110_when_control_is_msb() {
        let mut sv = StateVector::from_basis_states(3, vec![6]);
        cswap_gate(&mut sv, 2, &[1, 0]);

        assert_eq!(sv.amplitude[6].re, 0.0);
        assert_eq!(sv.amplitude[5].re, 1.0);
    }

    #[test]
    fn cswap_does_not_swap_when_control_is_zero() {
        let mut sv = StateVector::from_basis_states(3, vec![6]);
        cswap_gate(&mut sv, 0, &[1, 2]);

        assert_eq!(sv.amplitude[6].re, 1.0);
    }
}
