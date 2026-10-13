use crate::ir::ir::IR;

pub trait Backend {
    fn emit(&self, ir: &IR) -> Result<String, String>;
}

pub mod ascii;
pub mod ir_dump;
pub mod qasm2;
pub mod qasm3;
pub mod sim_backend;

pub use ascii::{AsciiBackend, emit_ascii};
pub use ir_dump::IrBackend;
pub use qasm2::{QasmBackend, emit_qasm2};
pub use qasm3::{Qasm3Backend, emit_qasm3};
pub use sim_backend::{
    DensityMatrixSimResult, StateVectorSimResult, simulate_density_matrix,
    simulate_density_matrix_noisy, simulate_statevector, simulate_statevector_noisy,
};
