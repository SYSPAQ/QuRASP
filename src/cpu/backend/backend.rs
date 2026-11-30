use num_complex::Complex;
use crate::cpu::backend::quantum_backend::QuantumBackend;
use crate::ir::hir::*;

pub trait QuantumState {
    fn validate_gate(&self, _gate: &HirGate) -> Result<(), String> {
        Ok(())
    }

    fn take_error(&mut self) -> Option<String> {
        None
    }
    fn apply_h(&mut self, target: usize);
    fn apply_x(&mut self, target: usize);
    fn apply_y(&mut self, target: usize);
    fn apply_z(&mut self, target: usize);
    fn apply_rx(&mut self, target: usize, theta: f64);
    fn apply_ry(&mut self, target: usize, theta: f64);
    fn apply_rz(&mut self, target: usize, theta: f64);
    fn apply_cnot(&mut self, controls: &[usize], target: usize);
    fn apply_cz(&mut self, control: usize, target: usize);
    fn apply_cswap(&mut self, control: usize, targets: &[usize]);
    fn apply_s(&mut self, target: usize);
    fn apply_t(&mut self, target: usize);
    fn apply_swap(&mut self, targets: &[usize]);
    fn apply_unitary_1q(&mut self, target: usize, matrix: &[Complex<f64>; 4]);
    fn apply_unitary_2q(&mut self, target0: usize, target1: usize, matrix: &[Complex<f64>; 16]);
}

pub struct Backend<T: QuantumState> {
    pub state: T,
    pub classical: Vec<usize>,
}

impl<T: QuantumState> Backend<T> {
    pub fn new(state: T) -> Self {
        Self {
            state,
            classical: vec![],
        }
    }
}

impl<T: QuantumState> QuantumBackend for Backend<T> {
    fn execute_gate(&mut self, gate: &HirGate) {
        match gate.kind {
            GateKind::H => {
                self.state.apply_h(gate.targets[0]);
            }
            GateKind::X => {
                self.state.apply_x(gate.targets[0]);
            }
            GateKind::Y => {
                self.state.apply_y(gate.targets[0]);
            }
            GateKind::Z => {
                self.state.apply_z(gate.targets[0]);
            }
            GateKind::CX => {
                self.state.apply_cnot(&gate.controls, gate.targets[0]);
            }
            GateKind::RX => {
                self.state.apply_rx(gate.targets[0], gate.params[0]);
            }
            GateKind::RY => {
                self.state.apply_ry(gate.targets[0], gate.params[0]);
            }
            GateKind::RZ => {
                self.state.apply_rz(gate.targets[0], gate.params[0]);
            }
            GateKind::CZ => {
                self.state.apply_cz(gate.controls[0], gate.targets[0]);
            }
            GateKind::CSWAP => {
                self.state.apply_cswap(gate.controls[0], &[gate.targets[0], gate.targets[1]]);
            }
            GateKind::S => {
                self.state.apply_s(gate.targets[0]);
            }
            GateKind::T => {
                self.state.apply_t(gate.targets[0]);
            }
            GateKind::SWAP => {
                self.state.apply_swap(&[gate.targets[0], gate.targets[1]]);
            }
            GateKind::Unitary1Q => {
                let mut u = [Complex::new(0.0, 0.0); 4];
                for (idx, slot) in u.iter_mut().enumerate() {
                    let re = gate.params.get(idx * 2).copied().unwrap_or(0.0);
                    let im = gate.params.get(idx * 2 + 1).copied().unwrap_or(0.0);
                    *slot = Complex::new(re, im);
                }
                self.state.apply_unitary_1q(gate.targets[0], &u);
            }
            GateKind::Unitary2Q => {
                let mut u = [Complex::new(0.0, 0.0); 16];
                for (idx, slot) in u.iter_mut().enumerate() {
                    let re = gate.params.get(idx * 2).copied().unwrap_or(0.0);
                    let im = gate.params.get(idx * 2 + 1).copied().unwrap_or(0.0);
                    *slot = Complex::new(re, im);
                }
                self.state.apply_unitary_2q(gate.targets[0], gate.targets[1], &u);
            }
            GateKind::I => {}
        }
    }
}

impl<T: QuantumState> Backend<T> {
    pub fn get_state(&self) -> &T {
        &self.state
    }

    pub fn get_state_mut(&mut self) -> &mut T {
        &mut self.state
    }

    pub fn set_classical_bit(&mut self, cbit: usize, value: usize) {
        if cbit >= self.classical.len() {
            self.classical.resize(cbit + 1, 0);
        }
        self.classical[cbit] = value;
    }

    pub fn get_classical_bit(&self, cbit: usize) -> usize {
        self.classical.get(cbit).copied().unwrap_or(0)
    }
}
