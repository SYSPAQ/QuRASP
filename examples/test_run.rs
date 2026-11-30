use qurasp::{AmplitudeOutput, NoiseModel, QuantumCircuit, SimOptions};
use std::f64::consts::PI;

fn print_amplitudes(label: &str, qc: &QuantumCircuit) {
    let r = qc.simulate_with(0, &SimOptions::new().amplitudes(AmplitudeOutput::Full));
    println!("[{label}] state vector, {} qubits", r.num_qubits);
    for a in &r.amplitudes {
        if a.probability > 1e-12 {
            println!("  |{}>  amplitude {:+.10} {:+.10}i  probability {:.10}", a.state, a.real, a.imag, a.probability);
        }
    }
}

fn controlled_phase(qc: &mut QuantumCircuit, control: usize, target: usize, theta: f64) {
    qc.rz(control, theta / 2.0);
    qc.rz(target, theta / 2.0);
    qc.cx(control, target);
    qc.rz(target, -theta / 2.0);
    qc.cx(control, target);
}

fn qft(qc: &mut QuantumCircuit, n: usize) {
    for j in (0..n).rev() {
        qc.h(j);
        for k in (0..j).rev() {
            controlled_phase(qc, k, j, PI / f64::powi(2.0, (j - k) as i32));
        }
    }
    for q in 0..n / 2 {
        qc.swap(q, n - 1 - q);
    }
}

fn layered(n: usize, layers: usize) -> QuantumCircuit {
    let mut qc = QuantumCircuit::new(n as u32);
    for l in 0..layers {
        for q in 0..n {
            qc.ry(q, 0.1 * (q + 1) as f64 + 0.05 * l as f64);
            qc.rz(q, 0.07 * (q + 2) as f64);
        }
        for q in (l % 2..n - 1).step_by(2) {
            qc.cx(q, q + 1);
        }
    }
    qc
}

fn main() {
    println!("QuRASP test run");
    println!();

    let mut bell = QuantumCircuit::new(2);
    bell.h(0).cx(0, 1);
    print_amplitudes("1 Bell state", &bell);

    let mut ghz = QuantumCircuit::new(3);
    ghz.h(0).cx(0, 1).cx(1, 2);
    print_amplitudes("2 GHZ state", &ghz);

    let mut q = QuantumCircuit::new(3);
    q.x(0);
    qft(&mut q, 3);
    print_amplitudes("3 QFT of |001> on 3 qubits", &q);

    println!("[4] 16-qubit layered circuit (gate fusion path): optimized vs unoptimized");
    let big = layered(16, 6);
    let full = SimOptions::new().amplitudes(AmplitudeOutput::Full);
    let a = big.simulate_with(0, &full.clone().optimize(true));
    let b = big.simulate_with(0, &full.optimize(false));
    let norm: f64 = a.amplitudes.iter().map(|e| e.probability).sum();
    println!("  norm {:.10}", norm);
    println!("  probability |0000000000000000> {:.10}", a.probability("0000000000000000"));
    println!("  fidelity optimized vs unoptimized {:.10}", a.fidelity(&b));

    println!("[5] Bell state as a density matrix");
    let dm = bell.simulate_dm(None);
    let reduced = bell.simulate_dm(Some(1));
    println!("  purity {:.10}", dm.purity());
    println!("  purity of qubit 0 after tracing out qubit 1 {:.10}", reduced.purity());
    println!("  probabilities {}", fmt(&dm.probabilities()));
    println!("  <Z0> {:.10}", dm.expectation_z(0));

    println!("[6] Bell state with depolarizing noise (p = 0.01 after 1-qubit gates, 0.02 after 2-qubit gates)");
    let mut noise = NoiseModel::new();
    noise.add_all_qubit_depolarizing(0.01).add_all_qubit_depolarizing_2q(0.02);
    let noisy = bell.simulate_dm_noisy(&noise, None);
    println!("  purity {:.10}", noisy.purity());
    println!("  probabilities {}", fmt(&noisy.probabilities()));
    println!("  fidelity with the ideal Bell state {:.10}", noisy.fidelity_with_state(&bell.simulate_with(0, &SimOptions::new().amplitudes(AmplitudeOutput::Full))));

    println!("[7] X on one qubit with amplitude damping (gamma = 0.1)");
    let mut x = QuantumCircuit::new(1);
    x.x(0);
    let mut damping = NoiseModel::new();
    damping.add_all_qubit_amplitude_damping(0.1);
    let r = x.simulate_dm_noisy(&damping, None);
    println!("  probabilities {}", fmt(&r.probabilities()));
    println!("  <Z0> {:.10}", r.expectation_z(0));
}

fn fmt(v: &[f64]) -> String {
    v.iter().map(|p| format!("{p:.10}")).collect::<Vec<_>>().join(" ")
}
