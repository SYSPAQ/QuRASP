use crate::ir::ir::{IR, IROp};

pub struct IrBackend;

impl crate::backends::Backend for IrBackend {
    fn emit(&self, ir: &IR) -> Result<String, String> {
        let mut s = String::new();
        s.push_str(&format!(
            "IR(num_qubits={}, num_cbits={})\n",
            ir.num_qubits, ir.num_cbits
        ));
        for (i, op) in ir.ops.iter().enumerate() {
            match op {
                IROp::Gate {
                    kind,
                    targets,
                    controls,
                    params,
                } => {
                    s.push_str(&format!(
                        "ops[{i}] Gate({kind:?}) t={targets:?} c={controls:?} p={params:?}\n"
                    ));
                }
                IROp::Measure { qubit, cbit } => {
                    s.push_str(&format!("ops[{i}] Measure(q{qubit} -> c{cbit})\n"));
                }
            }
        }
        Ok(s)
    }
}
