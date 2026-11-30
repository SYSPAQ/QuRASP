#[path = "../../paper_bench/workloads.rs"]
mod workloads;

use qurasp::backends::emit_qasm2;
use qurasp::ir::hir::HirOp;
use qurasp::ir::ir::{IROp, IR};
use workloads::*;

fn to_ir(n: usize, ops: &[HirOp]) -> IR {
    IR {
        num_qubits: n as u32,
        num_cbits: 0,
        ops: ops
            .iter()
            .filter_map(|o| match o {
                HirOp::Gate(g) => Some(IROp::Gate {
                    kind: g.kind,
                    targets: g.targets.iter().map(|&q| q as u32).collect(),
                    controls: g.controls.iter().map(|&q| q as u32).collect(),
                    params: g.params.clone(),
                }),
                HirOp::Measure(_) => None,
            })
            .collect(),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let dir = args.get(1).cloned().unwrap_or_else(|| "paper_qasm".into());
    let quick = args.iter().any(|a| a == "--quick");
    std::fs::create_dir_all(&dir).expect("cannot create output folder");
    let max = if quick { 16 } else { 28 };
    let (dm_big, sv_big) = if quick { (6, 16) } else { (12, 28) };
    let mut count = 0;
    let mut write = |name: &str, n: usize, ops: Vec<HirOp>| {
        let qasm = emit_qasm2(&to_ir(n, &ops));
        assert!(!qasm.contains("//"), "{name}_{n}: a gate has no OpenQASM 2 form");
        std::fs::write(format!("{dir}/{name}_{n}.qasm"), qasm).expect("cannot write QASM");
        count += 1;
    };
    for n in (2..=max).step_by(2) {
        write("qft", n, build_qft_circuit(n));
        write("hea", n, build_hea_circuit(n, 10, 42));
    }
    for n in [dm_big, sv_big] {
        write("rqc", n, build_rqc_circuit(n, 10, 42));
        write("ghz", n, build_ghz_circuit(n));
        write("micro1q", n, build_micro_circuit(n, 200, false));
        write("micro2q", n, build_micro_circuit(n, 200, true));
    }
    println!("wrote {count} circuits to {dir}");
}
