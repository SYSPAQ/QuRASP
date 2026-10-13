use crate::backend::quantum_backend::QuantumBackend;
use crate::ir::hir::*;
pub fn execute<B: QuantumBackend>(circuit: Vec<HirOp>, backend: &mut B) {
    for op in circuit {
        match op {
            HirOp::Gate(g) => {
                backend.execute_gate(&g);
            }
            HirOp::Measure(_) => {}
        }
    }
}
