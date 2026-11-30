use qurasp::{BlochVector, NoiseModel, QuantumCircuit, SimOptions};
use std::f64::consts::{FRAC_PI_2, PI};

fn close(v: &BlochVector, x: f64, y: f64, z: f64) -> bool {
    (v.x - x).abs() < 1e-12 && (v.y - y).abs() < 1e-12 && (v.z - z).abs() < 1e-12
}

fn one_qubit(build: impl Fn(&mut QuantumCircuit)) -> (BlochVector, BlochVector) {
    let mut qc = QuantumCircuit::new(1);
    build(&mut qc);
    (qc.bloch_vectors()[0], qc.simulate_dm(None).bloch_vectors()[0])
}

#[test]
fn cardinal_states() {
    let cases: Vec<(&str, Box<dyn Fn(&mut QuantumCircuit)>, [f64; 3])> = vec![
        ("|0>", Box::new(|_| {}), [0.0, 0.0, 1.0]),
        ("|1>", Box::new(|q| { q.x(0); }), [0.0, 0.0, -1.0]),
        ("|+>", Box::new(|q| { q.h(0); }), [1.0, 0.0, 0.0]),
        ("|->", Box::new(|q| { q.x(0).h(0); }), [-1.0, 0.0, 0.0]),
        ("|+i>", Box::new(|q| { q.h(0).s(0); }), [0.0, 1.0, 0.0]),
        ("|-i>", Box::new(|q| { q.h(0).s(0).z(0); }), [0.0, -1.0, 0.0]),
    ];
    for (name, build, [x, y, z]) in cases {
        let (sv, dm) = one_qubit(build);
        assert!(close(&sv, x, y, z), "{name} statevector: {sv}");
        assert!(close(&dm, x, y, z), "{name} density matrix: {dm}");
    }
}

#[test]
fn rotations_follow_the_angles() {
    for k in 0..12 {
        let a = 0.5 * k as f64;
        let (v, _) = one_qubit(|q| { q.ry(0, a); });
        assert!(close(&v, a.sin(), 0.0, a.cos()), "ry({a}): {v}");
        let (v, _) = one_qubit(|q| { q.h(0).rz(0, a); });
        assert!(close(&v, a.cos(), a.sin(), 0.0), "h then rz({a}): {v}");
    }
    let (v, _) = one_qubit(|q| { q.ry(0, 2.0 * PI / 3.0).rz(0, FRAC_PI_2); });
    assert!((v.theta() - 2.0 * PI / 3.0).abs() < 1e-12);
    assert!((v.phi() - FRAC_PI_2).abs() < 1e-12);
    assert!((v.length() - 1.0).abs() < 1e-12);
}

#[test]
fn qubit_order_and_swaps() {
    let mut qc = QuantumCircuit::new(3);
    qc.x(1).h(2);
    let b = qc.bloch_vectors();
    assert!(close(&b[0], 0.0, 0.0, 1.0));
    assert!(close(&b[1], 0.0, 0.0, -1.0));
    assert!(close(&b[2], 1.0, 0.0, 0.0));

    qc.swap(1, 2);
    for opts in [SimOptions::new().bloch(true), SimOptions::new().optimize(false).bloch(true)] {
        let r = qc.simulate_with(0, &opts);
        assert!(close(&r.bloch[1], 1.0, 0.0, 0.0), "{}", r.bloch[1]);
        assert!(close(&r.bloch[2], 0.0, 0.0, -1.0), "{}", r.bloch[2]);
    }
}

#[test]
fn entangled_qubits_sit_at_the_centre() {
    let mut bell = QuantumCircuit::new(2);
    bell.h(0).cx(0, 1);
    for v in bell.bloch_vectors().iter().chain(bell.simulate_dm(None).bloch_vectors().iter()) {
        assert!(v.length() < 1e-12, "{v}");
    }

    let reduced = bell.simulate_dm(Some(1));
    assert_eq!(reduced.bloch_vectors().len(), 1);
    assert!(reduced.bloch_vectors()[0].length() < 1e-12);

    let a = 0.7;
    let mut qc = QuantumCircuit::new(2);
    qc.ry(0, a).cx(0, 1);
    let r = qc.bloch_vectors();
    assert!((r[0].length() - a.cos().abs()).abs() < 1e-12);
    assert!((r[1].length() - a.cos().abs()).abs() < 1e-12);
}

#[test]
fn noise_shrinks_the_vector() {
    let gamma = 0.3;
    let mut nm = NoiseModel::new();
    nm.add_all_qubit_amplitude_damping(gamma);
    let mut qc = QuantumCircuit::new(1);
    qc.x(0);
    let v = qc.simulate_dm_noisy(&nm, None).bloch_vectors()[0];
    assert!(close(&v, 0.0, 0.0, 2.0 * gamma - 1.0), "{v}");

    let p = 0.15;
    let mut nm = NoiseModel::new();
    nm.add_all_qubit_depolarizing(p);
    let mut qc = QuantumCircuit::new(1);
    qc.h(0);
    let v = qc.simulate_dm_noisy(&nm, None).bloch_vectors()[0];
    assert!((v.length() - (1.0 - 4.0 * p / 3.0)).abs() < 1e-12, "{v}");
    assert!((v.purity() - (1.0 + v.length().powi(2)) / 2.0).abs() < 1e-15);
}

#[test]
fn statevector_and_density_matrix_agree_on_a_random_circuit() {
    let mut qc = QuantumCircuit::new(5);
    let mut seed = 7u64;
    let mut next = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 33) as usize
    };
    for _ in 0..60 {
        let (a, b) = (next() % 5, next() % 5);
        let t = (next() % 1000) as f64 / 100.0;
        match next() % 5 {
            0 => { qc.h(a); }
            1 => { qc.ry(a, t); }
            2 => { qc.rz(a, t); }
            3 if a != b => { qc.cx(a, b); }
            _ => { qc.rx(a, t); }
        }
    }
    let sv = qc.bloch_vectors();
    let dm = qc.simulate_dm(None).bloch_vectors();
    for q in 0..5 {
        let (s, d) = (sv[q], dm[q]);
        assert!(close(&s, d.x, d.y, d.z), "q{q}: {s} vs {d}");
    }
}

#[test]
fn trajectory_runs_have_no_vectors_and_svg_draws_each_qubit() {
    let mut qc = QuantumCircuit::new(2);
    qc.h(0).measure(0, 0).cx(0, 1);
    let r = qc.simulate(100);
    assert!(r.bloch_vectors().is_empty());
    assert!(r.bloch_svg().is_empty());

    let b = qc.bloch_vectors();
    assert!(b[0].length() < 1e-12 && b[1].length() < 1e-12);

    let mut qc = QuantumCircuit::new(7);
    qc.h(0).cx(0, 3).ry(5, 1.0);
    let svg = qc.simulate(0).bloch_svg();
    assert!(svg.starts_with("<svg"));
    assert!(svg.trim_end().ends_with("</svg>"));
    for q in 0..7 {
        assert!(svg.contains(&format!(">q{q}</text>")), "missing q{q}");
    }
}

#[test]
fn computed_only_when_asked() {
    let mut qc = QuantumCircuit::new(3);
    qc.h(0).ry(1, 0.4).cx(0, 2);

    let plain = qc.simulate(0);
    assert!(plain.bloch.is_empty());
    assert!(!plain.to_display_string().contains("Bloch vectors"));
    assert!(qc.simulate_dm(None).bloch.is_empty());
    assert!(!serde_json::to_string(&plain).unwrap().contains("bloch"));

    let asked = qc.simulate_with(0, &SimOptions::new().bloch(true));
    assert_eq!(asked.bloch.len(), 3);
    assert!(asked.to_display_string().contains("Bloch vectors"));
    for (a, b) in asked.bloch.iter().zip(plain.bloch_vectors()) {
        assert!(close(a, b.x, b.y, b.z));
    }
    let dm = qc.simulate_dm_with(None, &SimOptions::new().bloch(true));
    assert_eq!(dm.bloch.len(), 3);
}

#[test]
fn large_registers_need_the_option() {
    let mut qc = QuantumCircuit::new(21);
    qc.h(20).x(3);
    assert!(qc.simulate(0).bloch_vectors().is_empty());
    let b = qc.bloch_vectors();
    assert_eq!(b.len(), 21);
    assert!(close(&b[20], 1.0, 0.0, 0.0));
    assert!(close(&b[3], 0.0, 0.0, -1.0));
    assert!(close(&b[0], 0.0, 0.0, 1.0));
}
