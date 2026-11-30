use crate::cpu::backend::quantum_backend::QuantumBackend;
use crate::ir::hir::*;
pub fn execute<B: QuantumBackend>(circuit: Vec<HirOp>,backend: &mut B) {
    for op in circuit {
        match op {
            HirOp::Gate(g) => {
                backend.execute_gate(&g);
            }
            HirOp::Measure(_) => {
            }
        }
    }
}

pub fn execute_checked<T: crate::cpu::backend::backend::QuantumState>(
    circuit: &[HirOp],
    backend: &mut crate::cpu::backend::backend::Backend<T>,
) -> Result<(), String> {
    for op in circuit {
        if let HirOp::Gate(g) = op {
            backend.state.validate_gate(g)?;
            backend.execute_gate(g);
            if let Some(error) = backend.state.take_error() {
                return Err(error);
            }
        }
    }
    Ok(())
}
