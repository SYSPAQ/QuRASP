use crate::ir::hir::*;
pub trait QuantumBackend {
    fn execute_gate(&mut self, gate: &HirGate);
}
