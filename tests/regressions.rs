use num_complex::Complex;
use qurasp::density_matrix::density_matrix::DensityMatrix;
use qurasp::ir::hir::GateKind;
use qurasp::noise::channel::{KrausChannel1Q, KrausChannel2Q};
use qurasp::{NoiseModel, QuantumCircuit};
use std::time::Instant;

fn c(re: f64, im: f64) -> Complex<f64> {
    Complex::new(re, im)
}

#[test]
fn noise_is_applied_to_gates_the_optimizer_would_cancel() {
    let p = 0.02;
    let mut noise = NoiseModel::new();
    noise.add_all_qubit_depolarizing(p);

    for pairs in [1usize, 5, 10] {
        let mut qc = QuantumCircuit::new(1);
        for _ in 0..pairs {
            qc.x(0).x(0);
        }
        let res = qc.simulate_dm_noisy(&noise, None);
        let depth = 2 * pairs as i32;
        let expected = 0.5 + 0.5 * (1.0 - 4.0 * p / 3.0).powi(depth);
        let got = res.matrix_real[0][0];
        assert!(
            (got - expected).abs() < 1e-10,
            "depth {depth}: fidelity {got}, expected {expected}"
        );
    }
}

#[test]
fn zero_noise_extrapolation_folds_are_not_cancelled() {
    let mut noise = NoiseModel::new();
    noise.add_all_qubit_depolarizing(0.04);
    let z = |folds: usize| {
        let mut qc = QuantumCircuit::new(1);
        for _ in 0..folds {
            qc.x(0);
        }
        let r = qc.simulate_dm_noisy(&noise, None);
        r.matrix_real[0][0] - r.matrix_real[1][1]
    };
    let (e1, e3) = (z(1), z(3));
    assert!((e1 - e3).abs() > 1e-3, "e1={e1} e3={e3} should differ");
}

#[test]
fn gate_specific_noise_survives_gate_fusion() {
    let mut noise = NoiseModel::new();
    noise.add_gate_noise(GateKind::H, None, KrausChannel1Q::bit_flip(1.0));
    let mut qc = QuantumCircuit::new(1);
    qc.h(0).rz(0, 0.3).h(0);

    let mut reference = QuantumCircuit::new(1);
    reference.h(0).x(0).rz(0, 0.3).h(0).x(0);
    let a = qc.simulate_dm_noisy(&noise, None);
    let b = reference.simulate_dm(None);
    for r in 0..2 {
        for col in 0..2 {
            assert!((a.matrix_real[r][col] - b.matrix_real[r][col]).abs() < 1e-10);
            assert!((a.matrix_imag[r][col] - b.matrix_imag[r][col]).abs() < 1e-10);
        }
    }
}

#[test]
fn partial_measurement_counts_only_measured_bits() {
    let mut qc = QuantumCircuit::new(3);
    qc.x(1).x(2).measure(0, 0).measure(2, 1);
    let res = qc.simulate(100);
    let counts = res.counts.as_ref().unwrap();
    assert_eq!(counts.len(), 1, "{counts:?}");

    assert_eq!(counts.get("10"), Some(&100), "{counts:?}");
}

#[test]
fn mid_circuit_measurement_collapses_state_in_ideal_sv() {
    let mut qc = QuantumCircuit::new(1);
    qc.h(0).measure(0, 0).h(0).measure(0, 1);
    let shots = 4000;
    let res = qc.simulate(shots);
    let counts = res.counts.as_ref().unwrap();
    let ones: usize = counts
        .iter()
        .filter(|(k, _)| k.starts_with('1'))
        .map(|(_, v)| *v)
        .sum();
    let frac = ones as f64 / shots as f64;
    assert!((0.45..0.55).contains(&frac), "P(second=1) = {frac}, {counts:?}");
}

#[test]
fn mid_circuit_measurement_dephases_density_matrix() {
    let mut qc = QuantumCircuit::new(1);
    qc.h(0).measure(0, 0).h(0);
    let res = qc.simulate_dm(None);
    assert!((res.matrix_real[0][0] - 0.5).abs() < 1e-10, "{:?}", res.matrix_real);
    assert!(res.matrix_real[0][1].abs() < 1e-10);
}

#[test]
fn noisy_result_does_not_report_fake_amplitudes() {
    let mut noise = NoiseModel::new();
    noise.add_all_qubit_bit_flip(0.1);
    let mut qc = QuantumCircuit::new(1);
    qc.ry(0, 1.0).measure_all();
    let res = qc.simulate_noisy(&noise, 500);
    assert!(
        res.amplitudes.is_empty(),
        "noisy trajectories have no single statevector to report"
    );
}

#[test]
fn noisy_and_ideal_counts_use_the_same_keys() {
    let mut qc = QuantumCircuit::new(3);
    qc.x(0).measure(0, 0).measure(2, 1);
    let mut noise = NoiseModel::new();
    noise.add_readout_error(0.0, 0.0);
    let ideal = qc.simulate(50);
    let noisy = qc.simulate_noisy(&noise, 50);
    let k1: Vec<_> = ideal.counts.unwrap().into_keys().collect();
    let k2: Vec<_> = noisy.counts.unwrap().into_keys().collect();
    assert_eq!(k1, vec!["01".to_string()]);
    assert_eq!(k2, vec!["01".to_string()]);
}

#[test]
fn sampling_many_shots_on_20_qubits_is_fast() {
    let n = 20;
    let mut qc = QuantumCircuit::new(n);
    for q in 0..n as usize {
        qc.h(q);
    }
    qc.measure_all();
    let t = Instant::now();
    let res = qc.simulate(200_000);
    let elapsed = t.elapsed().as_secs_f64();
    let total: usize = res.counts.unwrap().values().sum();
    assert_eq!(total, 200_000);
    assert!(elapsed < 5.0, "took {elapsed:.2}s");
}

#[test]
fn stacked_one_qubit_channels_are_all_applied() {
    let (p, gamma) = (0.1, 0.3);
    let mut noise = NoiseModel::new();
    noise.add_all_qubit_depolarizing(p);
    noise.add_all_qubit_amplitude_damping(gamma);
    let mut qc = QuantumCircuit::new(1);
    qc.x(0);
    let res = qc.simulate_dm_noisy(&noise, None);

    let expected_p1 = (1.0 - 2.0 * p / 3.0) * (1.0 - gamma);
    assert!(
        (res.matrix_real[1][1] - expected_p1).abs() < 1e-10,
        "P1 = {}, expected {expected_p1}",
        res.matrix_real[1][1]
    );
}

fn pauli(i: usize) -> [Complex<f64>; 4] {
    match i {
        0 => [c(1., 0.), c(0., 0.), c(0., 0.), c(1., 0.)],
        1 => [c(0., 0.), c(1., 0.), c(1., 0.), c(0., 0.)],
        2 => [c(0., 0.), c(0., -1.), c(0., 1.), c(0., 0.)],
        _ => [c(1., 0.), c(0., 0.), c(0., 0.), c(-1., 0.)],
    }
}

fn kron_q1_q0(a_q1: &[Complex<f64>; 4], b_q0: &[Complex<f64>; 4]) -> [Complex<f64>; 16] {
    let mut m = [c(0., 0.); 16];
    for r in 0..4 {
        for col in 0..4 {
            let (r0, r1, c0, c1) = (r & 1, r >> 1, col & 1, col >> 1);
            m[r * 4 + col] = a_q1[r1 * 2 + c1] * b_q0[r0 * 2 + c0];
        }
    }
    m
}

#[test]
fn two_qubit_depolarizing_matches_kraus_on_three_qubits() {
    let p: f64 = 0.2;
    let mut ops = Vec::new();
    for a in 0..4 {
        for b in 0..4 {
            let w = if a == 0 && b == 0 {
                (1.0 - p).sqrt()
            } else {
                (p / 15.0).sqrt()
            };
            let mut k = kron_q1_q0(&pauli(a), &pauli(b));
            for e in k.iter_mut() {
                *e *= w;
            }
            ops.push(k);
        }
    }
    let generic = KrausChannel2Q::custom(ops);
    let fast = KrausChannel2Q::depolarizing_2q(p);

    let mut qc = QuantumCircuit::new(3);
    qc.h(0).cx(0, 1).cx(1, 2).ry(2, 0.7).rx(0, 0.4).ry(1, 1.1).t(1).cx(2, 1).h(2).rx(1, 0.9);
    let base = qc.simulate_dm(None);
    let to_dm = |r: &qurasp::DensityMatrixSimResult| {
        let dim = r.dimension;
        let mut dm = DensityMatrix::new_zero(3);
        for i in 0..dim {
            for j in 0..dim {
                dm.data[i * dim + j] = c(r.matrix_real[i][j], r.matrix_imag[i][j]);
            }
        }
        dm
    };
    let mut a = to_dm(&base);
    let mut b = to_dm(&base);
    a.apply_noise_2q(0, 2, &fast);
    b.apply_noise_2q(0, 2, &generic);
    for i in 0..a.data.len() {
        assert!(
            (a.data[i] - b.data[i]).norm() < 1e-12,
            "element {i}: fast {} vs kraus {}",
            a.data[i],
            b.data[i]
        );
    }
}
