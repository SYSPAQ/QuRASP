#[path = "../../paper_bench/workloads.rs"]
mod workloads;

use workloads::{build_ghz_circuit, build_hea_circuit, build_qft_circuit, build_rqc_circuit};
use qurasp::cpu::engine::{evolve_density_matrix, evolve_statevector};
use num_complex::Complex;
use qurasp::ir::hir::{GateKind, HirOp};
use qurasp::noise::noise_model::NoiseModel;
use qurasp::pass_manager::passmanager::passmanager;
use std::fmt::Write as _;
use std::io::Write as _;

const DEPTH: usize = 10;
const SEED: u64 = 42;

fn circuit(workload: &str, n: usize) -> Vec<HirOp> {
    match workload {
        "qft" => build_qft_circuit(n),
        "rqc" => build_rqc_circuit(n, DEPTH, SEED),
        "hea" => build_hea_circuit(n, DEPTH, SEED),
        "ghz" => build_ghz_circuit(n),
        _ => unreachable!(),
    }
}

fn ops_json(ops: &[HirOp]) -> String {
    let mut s = String::from("[");
    for (i, op) in ops.iter().enumerate() {
        let HirOp::Gate(g) = op else { continue };
        let name = match g.kind {
            GateKind::H => "h",
            GateKind::X => "x",
            GateKind::Y => "y",
            GateKind::Z => "z",
            GateKind::S => "s",
            GateKind::T => "t",
            GateKind::RX => "rx",
            GateKind::RY => "ry",
            GateKind::RZ => "rz",
            GateKind::CX => "cx",
            GateKind::CZ => "cz",
            GateKind::SWAP => "swap",
            k => panic!("gate {k:?} not exported"),
        };
        let qubits: Vec<String> =
            g.controls.iter().chain(g.targets.iter()).map(|q| q.to_string()).collect();
        let params: Vec<String> = g.params.iter().map(|p| format!("{p:.17e}")).collect();
        if i > 0 {
            s.push(',');
        }
        let _ = write!(s, "[\"{name}\",[{}],[{}]]", qubits.join(","), params.join(","));
    }
    s.push(']');
    s
}

fn nums(v: &[Complex<f64>]) -> (String, String) {
    let re: Vec<String> = v.iter().map(|c| format!("{:.17e}", c.re)).collect();
    let im: Vec<String> = v.iter().map(|c| format!("{:.17e}", c.im)).collect();
    (re.join(","), im.join(","))
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let out = args.get(1).cloned().unwrap_or_else(|| "fidelity_export.jsonl".into());
    let p: f64 = args.get(2).and_then(|x| x.parse().ok()).unwrap_or(0.001);
    let mut file = std::fs::File::create(&out).expect("cannot create output file");

    let mut noise = NoiseModel::new();
    noise.add_all_qubit_depolarizing(p);
    noise.add_all_qubit_depolarizing_2q(2.0 * p);

    let workloads = ["qft", "rqc", "hea", "ghz"];
    let mut lines = 0;
    let mut emit = |mode: &str, w: &str, n: usize, written: &[HirOp], state: &[Complex<f64>], p: f64| {
        let (re, im) = nums(state);
        writeln!(
            file,
            "{{\"mode\":\"{mode}\",\"workload\":\"{w}\",\"n\":{n},\"p\":{p},\"ops\":{},\"re\":[{re}],\"im\":[{im}]}}",
            ops_json(written)
        )
        .unwrap();
        lines += 1;
        println!("{mode:<18} {w:<4} {n:>2} qubits");
    };

    for w in workloads {
        for n in [2, 4, 6, 8, 10, 12, 14, 16] {
            let written = circuit(w, n);
            let mut sv = evolve_statevector(n, &passmanager(written.clone(), n));
            sv.canonicalize();
            emit("statevector", w, n, &written, &sv.amplitude, 0.0);
        }
        for n in [2, 4, 6] {
            let written = circuit(w, n);
            let rho = evolve_density_matrix(n, &passmanager(written.clone(), n), None);
            emit("density_matrix", w, n, &written, &rho.data, 0.0);

            let rho = evolve_density_matrix(n, &written, Some(&noise));
            emit("density_matrix_noisy", w, n, &written, &rho.data, p);
        }
    }
    println!("Wrote {lines} results to {out}");
}
