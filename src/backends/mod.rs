use crate::ir::ir::IR;

pub trait Backend {
    fn emit(&self, ir: &IR) -> Result<String, String>;
}

pub mod ascii;
pub mod ir_dump;
pub mod qasm2;
pub mod qasm3;
pub mod sim_backend;

pub use ascii::{emit_ascii, AsciiBackend};
pub use ir_dump::IrBackend;
pub use qasm2::{emit_qasm2, QasmBackend};
pub use qasm3::{emit_qasm3, Qasm3Backend};
pub use sim_backend::{
    simulate_density_matrix, simulate_density_matrix_noisy, simulate_density_matrix_noisy_with,
    simulate_density_matrix_with, simulate_statevector, simulate_statevector_noisy,
    simulate_statevector_noisy_with, simulate_statevector_with,
    AmplitudeOutput, DensityMatrixSimResult, SimOptions, StateVectorSimResult,
};
