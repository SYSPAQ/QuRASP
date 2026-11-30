use qurasp::ir::hir::GateKind;
use qurasp::noise::channel::{KrausChannel1Q, KrausChannel2Q};
use qurasp::{AmplitudeOutput, NoiseModel, QuantumCircuit, SimOptions};
use std::collections::BTreeMap;

fn ghz(n: u32) -> QuantumCircuit {
    let mut qc = QuantumCircuit::new(n);
    qc.h(0);
    for q in 1..n as usize {
        qc.cx(q - 1, q);
    }
    qc
}

fn noisy_model() -> NoiseModel {
    let mut nm = NoiseModel::new();
    nm.add_all_qubit_depolarizing(0.03)
        .add_all_qubit_amplitude_damping(0.02)
        .add_all_qubit_depolarizing_2q(0.05)
        .add_readout_error(0.03, 0.01);
    nm
}

#[test]
fn same_seed_gives_same_counts() {
    let mut qc = ghz(4);
    qc.ry(2, 0.4).measure_all();
    let o = SimOptions::new().seed(1234);
    assert_eq!(qc.simulate_with(5000, &o).counts, qc.simulate_with(5000, &o).counts);
    let nm = noisy_model();
    assert_eq!(qc.simulate_noisy_with(&nm, 3000, &o).counts, qc.simulate_noisy_with(&nm, 3000, &o).counts);
}

#[test]
fn different_seeds_give_different_counts() {
    let mut qc = ghz(4);
    qc.ry(2, 0.4).measure_all();
    let a = qc.simulate_with(5000, &SimOptions::new().seed(1)).counts;
    let b = qc.simulate_with(5000, &SimOptions::new().seed(2)).counts;
    assert_ne!(a, b);
}

#[test]
fn reported_seed_reproduces_an_unseeded_run() {
    let mut qc = ghz(3);
    qc.measure_all();
    let nm = noisy_model();
    let first = qc.simulate_noisy(&nm, 2000);
    let again = qc.simulate_noisy_with(&nm, 2000, &SimOptions::new().seed(first.seed));
    assert_eq!(first.counts, again.counts);
}

#[test]
fn counts_do_not_depend_on_thread_count() {
    let mut qc = ghz(5);
    qc.rx(3, 1.1).measure_all();
    let nm = noisy_model();
    let o = SimOptions::new().seed(99);
    let run = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
        pool.install(|| (qc.simulate_with(20_000, &o).counts, qc.simulate_noisy_with(&nm, 2_000, &o).counts))
    };
    assert_eq!(run(1), run(2));
    assert_eq!(run(1), run(3));
}

#[test]
fn optimize_false_keeps_every_gate() {
    let mut qc = QuantumCircuit::new(3);
    qc.h(0).h(0).rz(1, 0.3).rz(1, -0.3).x(2).cx(0, 2).t(1).h(1);
    let a = qc.simulate_with(0, &SimOptions::new().optimize(true));
    let b = qc.simulate_with(0, &SimOptions::new().optimize(false));
    for (x, y) in a.amplitudes.iter().zip(&b.amplitudes) {
        assert!((x.real - y.real).abs() < 1e-12 && (x.imag - y.imag).abs() < 1e-12);
    }
}

#[test]
fn amplitude_output_modes() {
    let qc = ghz(3);
    assert_eq!(qc.simulate(0).amplitudes.len(), 8);
    let nz = qc.simulate_with(0, &SimOptions::new().amplitudes(AmplitudeOutput::NonZero));
    assert_eq!(nz.amplitudes.iter().map(|e| e.state.as_str()).collect::<Vec<_>>(), vec!["000", "111"]);
    let none = qc.simulate_with(0, &SimOptions::new().amplitudes(AmplitudeOutput::None));
    assert!(none.amplitudes.is_empty());

    let big = QuantumCircuit::new(21).simulate(0);
    assert!(big.amplitudes.is_empty());
    assert!(big.notes.iter().any(|n| n.contains("omitted")));
}

#[test]
fn probability_helper_works_for_exact_and_sampled_results() {
    let mut qc = QuantumCircuit::new(1);
    qc.x(0);
    assert!((qc.simulate(0).probability("1") - 1.0).abs() < 1e-12);
    qc.measure_all();
    let mut nm = NoiseModel::new();
    nm.add_all_qubit_bit_flip(0.0);
    assert!((qc.simulate_noisy(&nm, 100).probability("1") - 1.0).abs() < 1e-12);
    assert!((qc.simulate_noisy(&nm, 100).frequency("1") - 1.0).abs() < 1e-12);
}

#[test]
fn gate_specific_2q_noise_only_hits_that_pair() {
    let one = num_complex::Complex::new(1.0, 0.0);
    let mut flip_target = [num_complex::Complex::new(0.0, 0.0); 16];
    for (r, c) in [(0, 2), (2, 0), (1, 3), (3, 1)] {
        flip_target[r * 4 + c] = one;
    }
    let mut nm = NoiseModel::new();
    nm.add_gate_noise_2q(GateKind::CX, Some((0, 1)), KrausChannel2Q::custom(vec![flip_target]));

    let mut qc = QuantumCircuit::new(3);
    qc.cx(0, 1).cx(0, 2);
    let r = qc.simulate_dm_noisy(&nm, None);

    assert!((r.matrix_real[2][2] - 1.0).abs() < 1e-12, "{:?}", r.matrix_real);
}

#[test]
fn three_qubit_gates_get_one_qubit_noise_on_each_qubit() {
    let p = 0.1;
    let mut nm = NoiseModel::new();
    nm.add_gate_noise(GateKind::CX, None, KrausChannel1Q::bit_flip(p));
    let mut qc = QuantumCircuit::new(3);
    qc.toffoli(0, 1, 2);
    let r = qc.simulate_dm_noisy(&nm, None);

    let p000 = (1.0 - p).powi(3);
    assert!((r.matrix_real[0][0] - p000).abs() < 1e-12);
    assert!((r.matrix_real[7][7] - p * p * p).abs() < 1e-12);
}

#[test]
fn readout_error_only_still_allows_optimization_and_matches_rates() {
    let mut nm = NoiseModel::new();
    nm.add_readout_error(0.2, 0.0);
    assert!(!nm.has_gate_noise());
    let mut qc = QuantumCircuit::new(1);
    qc.x(0).measure_all();
    let r = qc.simulate_noisy_with(&nm, 40_000, &SimOptions::new().seed(5));
    let p0 = r.frequency("0");
    assert!(r.probability("0").abs() < 1e-12, "exact state is |1>");
    assert!((p0 - 0.2).abs() < 0.01, "P(0) = {p0}");
}

fn dm_diagonal_as_counts(qc: &QuantumCircuit, nm: &NoiseModel) -> Vec<f64> {
    let r = qc.simulate_dm_noisy(nm, None);
    (0..r.dimension).map(|i| r.matrix_real[i][i]).collect()
}

#[test]
fn trajectories_match_density_matrix_within_statistics() {
    let mut qc = ghz(3);
    qc.ry(1, 0.9).cz(1, 2).h(2).swap(0, 2).rx(0, 0.5);
    let mut nm = NoiseModel::new();
    nm.add_all_qubit_depolarizing(0.04)
        .add_all_qubit_amplitude_damping(0.05)
        .add_all_qubit_phase_damping(0.03)
        .add_all_qubit_depolarizing_2q(0.06);
    let exact = dm_diagonal_as_counts(&qc, &nm);
    let shots = 40_000;
    let res = qc.simulate_noisy_with(&nm, shots, &SimOptions::new().seed(11));
    let counts: BTreeMap<String, usize> = res.counts.unwrap();
    for (i, &p) in exact.iter().enumerate() {
        let key = format!("{:03b}", i);
        let f = *counts.get(&key).unwrap_or(&0) as f64 / shots as f64;
        let sigma = (p * (1.0 - p) / shots as f64).sqrt().max(1e-4);
        assert!((f - p).abs() < 5.0 * sigma, "{key}: sampled {f:.4}, exact {p:.4}");
    }
}

#[test]
fn mid_circuit_trajectories_match_density_matrix() {
    let mut qc = QuantumCircuit::new(2);
    qc.h(0).ry(1, 0.7).measure(0, 0).cx(0, 1).h(0);
    let exact = qc.simulate_dm(None);

    let mut qm = qc.clone();
    qm.measure(0, 0).measure(1, 1);
    let shots = 40_000;
    let res = qm.simulate_with(shots, &SimOptions::new().seed(3));
    let counts = res.counts.unwrap();
    for i in 0..4 {
        let p = exact.matrix_real[i][i];
        let key = format!("{:02b}", i);
        let f = *counts.get(&key).unwrap_or(&0) as f64 / shots as f64;
        let sigma = (p * (1.0 - p) / shots as f64).sqrt().max(1e-4);
        assert!((f - p).abs() < 5.0 * sigma, "{key}: sampled {f:.4}, exact {p:.4}");
    }
}

#[test]
fn old_single_channel_json_still_loads() {
    let ch = serde_json::to_string(&KrausChannel1Q::depolarizing(0.01)).unwrap();
    let json = format!(r#"{{"all_1q": {ch}, "all_2q": null, "default_readout": null}}"#);
    let nm = NoiseModel::from_json(&json).unwrap();
    assert_eq!(nm.all_1q.len(), 1);
    assert!(nm.all_2q.is_empty());
}

#[test]
fn gate_noise_survives_json_roundtrip() {
    let mut nm = noisy_model();
    nm.add_gate_noise(GateKind::H, Some(2), KrausChannel1Q::phase_flip(0.2));
    nm.add_gate_noise_2q(GateKind::CZ, Some((0, 1)), KrausChannel2Q::depolarizing_2q(0.1));
    let back = NoiseModel::from_json(&serde_json::to_string(&nm).unwrap()).unwrap();
    assert_eq!(back.all_1q.len(), 2);
    assert_eq!(back.gate_noise_1q.len(), 1);
    assert_eq!(back.gate_noise_2q.len(), 1);
    assert_eq!(back.gate_noise_2q[0].qubits, Some((0, 1)));
}

#[test]
fn invalid_channel_is_rejected_on_load() {
    let bad = KrausChannel1Q::custom(vec![[
        num_complex::Complex::new(0.5, 0.0),
        num_complex::Complex::new(0.0, 0.0),
        num_complex::Complex::new(0.0, 0.0),
        num_complex::Complex::new(0.5, 0.0),
    ]]);
    let mut nm = NoiseModel::new();
    nm.add_all_qubit_channel(bad);
    let err = NoiseModel::from_json(&serde_json::to_string(&nm).unwrap()).unwrap_err();
    assert!(err.contains("not trace preserving"), "{err}");
}

#[test]
fn native_toffoli_equals_textbook_decomposition() {
    for input in 0..8usize {
        let mut a = QuantumCircuit::new(3);
        let mut b = QuantumCircuit::new(3);
        for q in 0..3 {
            if (input >> q) & 1 == 1 {
                a.x(q);
                b.x(q);
            }
            a.h(q).t(q);
            b.h(q).t(q);
        }
        a.ccx(0, 1, 2);
        b.ccx_decomposed(0, 1, 2);
        let (ra, rb) = (a.simulate(0), b.simulate(0));

        let mut ov = num_complex::Complex::new(0.0, 0.0);
        for (x, y) in ra.amplitudes.iter().zip(&rb.amplitudes) {
            ov += num_complex::Complex::new(x.real, -x.imag) * num_complex::Complex::new(y.real, y.imag);
        }
        assert!((ov.norm() - 1.0).abs() < 1e-12, "input {input}: overlap {}", ov.norm());
    }
}

#[test]
fn compact_named_channel_json_loads_and_matches_constructor() {
    let json = r#"{
        "all_1q": [ {"kind": {"depolarizing": {"p": 0.02}}}, {"kind": {"amplitude_damping": {"gamma": 0.1}}} ],
        "all_2q": [ {"kind": {"depolarizing": {"p": 0.05}}} ],
        "gate_noise_1q": [ {"gate": "H", "qubit": 0, "channel": {"kind": {"phase_flip": {"p": 0.3}}}} ],
        "default_readout": {"p0_given_1": 0.02, "p1_given_0": 0.01}
    }"#;
    let nm = NoiseModel::from_json(json).unwrap();
    assert_eq!(nm.all_1q[0].operators.len(), 4);
    assert_eq!(nm.all_1q[1].operators.len(), 2);
    assert_eq!(nm.all_2q[0].operators.len(), 16);
    let mut built = NoiseModel::new();
    built
        .add_all_qubit_depolarizing(0.02)
        .add_all_qubit_amplitude_damping(0.1)
        .add_all_qubit_depolarizing_2q(0.05)
        .add_readout_error(0.02, 0.01);
    built.add_gate_noise(GateKind::H, Some(0), KrausChannel1Q::phase_flip(0.3));
    let qc = {
        let mut q = ghz(2);
        q.h(0).ry(1, 0.3);
        q
    };
    let (a, b) = (qc.simulate_dm_noisy(&nm, None), qc.simulate_dm_noisy(&built, None));
    assert_eq!(a.matrix_real, b.matrix_real);
}

#[test]
fn named_kind_wins_over_mismatched_operators() {
    let mut ch = KrausChannel1Q::depolarizing(0.1);
    ch.operators = KrausChannel1Q::bit_flip(0.4).operators;
    let mut nm = NoiseModel::new();
    nm.add_all_qubit_channel(ch);
    let back = NoiseModel::from_json(&serde_json::to_string(&nm).unwrap()).unwrap();
    assert_eq!(back.all_1q[0].operators, KrausChannel1Q::depolarizing(0.1).operators);
}

#[test]
fn readme_noise_json_examples_load() {
    let readme = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/README.md")).unwrap();
    let start = readme.find("## Noise model JSON").expect("section exists");
    let section = &readme[start..];
    let blocks: Vec<&str> = section.split("```json").skip(1).take(2).map(|b| b.split("```").next().unwrap()).collect();
    assert_eq!(blocks.len(), 2);
    let full = NoiseModel::from_json(blocks[0]).expect("full example loads");
    assert_eq!(full.all_1q.len(), 2);
    assert_eq!(full.gate_noise_2q[0].qubits, Some((0, 1)));
    let generic = format!(r#"{{"all_1q": [{}]}}"#, blocks[1]);
    NoiseModel::from_json(&generic).expect("generic channel example loads");
}

#[test]
fn density_matrix_result_helpers() {
    let mut bell = QuantumCircuit::new(2);
    bell.h(0).cx(0, 1);
    let full = bell.simulate_dm(None);
    assert!((full.purity() - 1.0).abs() < 1e-12);
    let reduced = bell.simulate_dm(Some(1));
    assert!((reduced.purity() - 0.5).abs() < 1e-12);
    assert_eq!(full.probabilities().len(), 4);
    let mut one = QuantumCircuit::new(2);
    one.x(1);
    let r = one.simulate_dm(None);
    assert!((r.expectation_z(0) - 1.0).abs() < 1e-12);
    assert!((r.expectation_z(1) + 1.0).abs() < 1e-12);
}
