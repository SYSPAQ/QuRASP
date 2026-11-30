use num_complex::Complex;
use qurasp::cpu::backend::backend::Backend;
use qurasp::cpu::backend::quantum_backend::QuantumBackend;
use qurasp::cpu::state_vector::statevector::StateVector;
use qurasp::cpu::engine::{cpu_cost_model, COSTS_ENV, FUSION_ENV};
use qurasp::ir::hir::{GateKind, HirGate};
use qurasp::{AmplitudeOutput, QuantumCircuit, SimOptions};
use std::f64::consts::PI;
use std::time::Instant;

fn layered(n: usize) -> QuantumCircuit {
    let mut qc = QuantumCircuit::new(n as u32);
    for l in 0..10 {
        for q in 0..n {
            qc.ry(q, 0.3 + 0.1 * q as f64 + 0.2 * l as f64);
            qc.rz(q, 0.7 - 0.05 * q as f64 + 0.1 * l as f64);
        }
        for q in 0..n - 1 {
            qc.cx(q, q + 1);
        }
    }
    qc
}

fn qft(n: usize) -> QuantumCircuit {
    let mut qc = QuantumCircuit::new(n as u32);
    for i in 0..n {
        qc.ry(i, 0.2 + 0.1 * i as f64);
    }
    for i in (0..n).rev() {
        qc.h(i);
        for j in (0..i).rev() {
            let a = PI / (1u64 << (i - j)) as f64;
            qc.rz(j, a / 2.0).cx(i, j).rz(j, -a / 2.0).cx(i, j).rz(i, a / 2.0);
        }
    }
    qc
}

fn set_env(k: &str, v: &str) {
    unsafe { std::env::set_var(k, v) };
}

fn best_of<F: FnMut()>(mut f: F) -> f64 {
    f();
    (0..5)
        .map(|_| {
            let t = Instant::now();
            f();
            t.elapsed().as_secs_f64()
        })
        .fold(f64::INFINITY, f64::min)
}

fn main() {
    let n: usize = std::env::args().nth(1).and_then(|s| s.parse().ok()).unwrap_or(26);
    let threads = std::thread::available_parallelism().map(|t| t.get()).unwrap_or(1);
    println!("{n} qubits ({:.2} GB state), {threads} threads", (16u64 << n) as f64 / 1e9);
    let mut b = Backend::new(StateVector::new_zero(n));
    let s = 1.0 / ((1u64 << n) as f64).sqrt();
    b.state.amplitude.iter_mut().for_each(|a| *a = Complex::new(s, 0.0));

    let places = |k: usize| -> Vec<Vec<usize>> { vec![(0..k).collect(), (n / 2..n / 2 + k).collect(), (n - k..n).collect()] };
    let avg = |v: Vec<f64>| v.iter().sum::<f64>() / v.len() as f64;
    let gate = |kind, targets: Vec<usize>, controls: Vec<usize>, params: Vec<f64>| HirGate { kind, targets, controls, params };

    let mut base = 0.0;
    let row = |name: &str, t: f64, base: &mut f64| {
        if *base == 0.0 {
            *base = t;
        }
        println!("{name:>22}: {:>8.1} ms  {:>5.0} tenths", t * 1e3, 10.0 * t / *base);
    };
    let u1 = [Complex::new(0.6, 0.0), Complex::new(0.0, 0.8), Complex::new(0.0, 0.8), Complex::new(0.6, 0.0)];
    let t = avg(places(1).iter().map(|q| best_of(|| b.state.apply_controlled_unitary_1q(&[], q[0], &u1))).collect());
    row("1-qubit unitary", t, &mut base);
    for (name, kind, params) in [("H", GateKind::H, vec![]), ("RZ", GateKind::RZ, vec![0.3]), ("RY", GateKind::RY, vec![0.3])] {
        let t = avg(places(1).iter().map(|q| best_of(|| b.execute_gate(&gate(kind, vec![q[0]], vec![], params.clone())))).collect());
        row(name, t, &mut base);
    }
    for (name, kind) in [("CX", GateKind::CX), ("CZ", GateKind::CZ)] {
        let t = avg(places(2).iter().map(|q| best_of(|| b.execute_gate(&gate(kind, vec![q[1]], vec![q[0]], vec![])))).collect());
        row(name, t, &mut base);
    }
    let mut tenths = vec![10u32];
    for k in 2..=5 {
        let dim = 1 << k;
        let u: Vec<Complex<f64>> = (0..dim * dim).map(|i| Complex::new(((i * 7) % 11) as f64 * 0.01, ((i * 3) % 5) as f64 * 0.01)).collect();
        let t = avg(places(k).iter().map(|q| best_of(|| b.state.apply_dense(q, &u))).collect());
        row(&format!("dense {k}-qubit block"), t, &mut base);
        tenths.push(((10.0 * t / base).round() as u32).max(10));
    }
    println!("\nMemory traffic of a 1-qubit pass: {:.1} GB/s", (32u64 << n) as f64 / base / 1e9);
    drop(b);
    let measured = |w: usize| tenths[..w].iter().map(|t| t.to_string()).collect::<Vec<_>>().join(",");
    println!("Measured model: {COSTS_ENV}={}", measured(5));

    let builtin = cpu_cost_model().tenths.iter().map(|t| t.to_string()).collect::<Vec<_>>().join(",");
    let configs: Vec<(String, Option<String>)> = vec![
        ("no fusion".into(), None),
        (format!("built-in {builtin}"), Some(builtin.clone())),
        (format!("measured {}", measured(5)), Some(measured(5))),
        (format!("measured, max 4: {}", measured(4)), Some(measured(4))),
        (format!("measured, max 3: {}", measured(3)), Some(measured(3))),
    ];
    let sizes: Vec<usize> = [22usize, 24].into_iter().filter(|&s| s <= n).collect();
    println!("\nWhole circuits (seconds, warm, best of 3):");
    print!("{:>34}", "");
    for s in &sizes {
        print!(" {:>10} {:>10}", format!("layered {s}"), format!("qft {s}"));
    }
    println!();
    let circuits: Vec<QuantumCircuit> = sizes.iter().flat_map(|&s| [layered(s), qft(s)]).collect();
    let o = SimOptions::new().amplitudes(AmplitudeOutput::None);
    for (name, costs) in &configs {
        set_env(FUSION_ENV, if costs.is_some() { "1" } else { "0" });
        if let Some(c) = costs {
            set_env(COSTS_ENV, c);
        }
        print!("{name:>34}");
        for qc in &circuits {
            let t = {
                qc.simulate_with(0, &o);
                (0..3)
                    .map(|_| {
                        let t = Instant::now();
                        qc.simulate_with(0, &o);
                        t.elapsed().as_secs_f64()
                    })
                    .fold(f64::INFINITY, f64::min)
            };
            print!(" {:>10.3}", t);
            use std::io::Write;
            std::io::stdout().flush().ok();
        }
        println!();
    }
}
