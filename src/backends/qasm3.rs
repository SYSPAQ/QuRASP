use crate::ir::hir::GateKind;
use crate::ir::ir::{IROp, IR};

pub struct Qasm3Backend;

impl crate::backends::Backend for Qasm3Backend {
    fn emit(&self, ir: &IR) -> Result<String, String> {
        Ok(emit_qasm3(ir))
    }
}

pub fn emit_qasm3(ir: &IR) -> String {
    let mut out = String::new();

    out.push_str("OPENQASM 3.0;\n");
    out.push_str("include \"stdgates.inc\";\n\n");

    out.push_str(&format!("qubit[{}] q;\n", ir.num_qubits));
    out.push_str(&format!("bit[{}] c;\n\n", ir.num_cbits.max(1)));

    for op in &ir.ops {
        match op {
            IROp::Gate {
                kind,
                targets,
                controls,
                params,
            } => {
                out.push_str(&qasm3_gate(*kind, targets, controls, params));
            }
            IROp::Measure { qubit, cbit } => {
                out.push_str(&format!("c[{cbit}] = measure q[{qubit}];\n"));
            }
        }
    }

    out
}

fn qasm3_gate(kind: GateKind, t: &[u32], c: &[u32], p: &[f64]) -> String {
    match kind {
        GateKind::H => format!("h q[{}];\n", t[0]),
        GateKind::X => format!("x q[{}];\n", t[0]),
        GateKind::Y => format!("y q[{}];\n", t[0]),
        GateKind::Z => format!("z q[{}];\n", t[0]),
        GateKind::S => format!("s q[{}];\n", t[0]),

        GateKind::T => format!("t q[{}];\n", t[0]),

        GateKind::CX => match c.len() {
            1 => format!("cx q[{}], q[{}];\n", c[0], t[0]),
            2 => format!("ccx q[{}], q[{}], q[{}];\n", c[0], c[1], t[0]),
            n => {
                let ctrls: Vec<String> = c.iter().map(|q| format!("q[{}]", q)).collect();
                format!("ctrl({}) @ x {}, q[{}];\n", n, ctrls.join(", "), t[0])
            }
        },
        GateKind::CZ => format!("cz q[{}], q[{}];\n", c[0], t[0]),
        GateKind::SWAP => format!("swap q[{}], q[{}];\n", t[0], t[1]),
        GateKind::CSWAP => format!("cswap q[{}], q[{}], q[{}];\n", c[0], t[0], t[1]),
        GateKind::RX => format!("rx({}) q[{}];\n", p[0], t[0]),
        GateKind::RY => format!("ry({}) q[{}];\n", p[0], t[0]),
        GateKind::RZ => format!("rz({}) q[{}];\n", p[0], t[0]),
        GateKind::Unitary1Q => format!("// Unitary1Q on q[{}]\n", t[0]),
        GateKind::Unitary2Q => format!("// Unitary2Q on q[{}], q[{}]\n", t[0], t[1]),
        GateKind::I => String::new(),
    }
}
