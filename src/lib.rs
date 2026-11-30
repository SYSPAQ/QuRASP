pub mod backends;
pub mod circuit;
pub mod cpu;
pub mod frontend;
pub mod fusion;
pub mod ir;
pub mod noise;
pub mod pass_manager;
pub mod representation;

pub use cpu::{backend, density_matrix, execution, gates, measurement, state_vector};

pub use circuit::quantum_circuit::QuantumCircuit;
pub use backends::{AmplitudeOutput, DensityMatrixSimResult, SimOptions, StateVectorSimResult};
pub use noise::noise_model::NoiseModel;
pub use representation::bloch::BlochVector;

#[cfg(test)]
mod tests {
    use crate::cpu::backend::backend::{Backend, QuantumState};
    use crate::cpu::execution::execution::execute;
    use crate::ir::hir::{GateKind, HirCircuit};
    use crate::pass_manager::passmanager::passmanager;
    use crate::cpu::state_vector::statevector::StateVector;
    use num_complex::Complex;
    use std::f64::consts::{FRAC_1_SQRT_2, PI};

    #[test]
    fn test_hadamard_inplace() {
        let mut sv = StateVector::new_zero(1);
        sv.apply_h(0);
        let expected = FRAC_1_SQRT_2;
        assert!((sv.amplitude[0].re - expected).abs() < 1e-12);
        assert!((sv.amplitude[1].re - expected).abs() < 1e-12);
    }

    #[test]
    fn test_cnot_bell_state() {
        let mut sv = StateVector::new_zero(2);
        sv.apply_h(0);
        sv.apply_cnot(&[0], 1);
        sv.canonicalize();
        let expected = FRAC_1_SQRT_2;
        assert!((sv.amplitude[0].re - expected).abs() < 1e-12);
        assert!((sv.amplitude[1].re).abs() < 1e-12);
        assert!((sv.amplitude[2].re).abs() < 1e-12);
        assert!((sv.amplitude[3].re - expected).abs() < 1e-12);
    }

    #[test]
    fn test_virtual_swap_and_canonicalize() {
        let mut sv = StateVector::from_basis_states(2, vec![1]);
        sv.apply_swap(&[0, 1]);
        sv.canonicalize();
        assert!((sv.amplitude[2].re - 1.0).abs() < 1e-12);
        assert!((sv.amplitude[1].re).abs() < 1e-12);
    }

    #[test]
    fn test_specialized_diagonal_gates() {
        let mut sv = StateVector::new_zero(2);
        sv.apply_h(0);
        sv.apply_h(1);

        sv.apply_z(0);
        sv.apply_s(1);
        sv.apply_cz(0, 1);
        sv.canonicalize();
        let total_prob: f64 = sv.amplitude.iter().map(|c| c.norm_sqr()).sum();
        assert!((total_prob - 1.0).abs() < 1e-12);
    }

    #[test]
    fn test_gate_fusion_fidelity() {
        let n = 4;
        let mut raw_ops = Vec::new();
        for q in 0..n {
            raw_ops.push(HirCircuit::hir_rep(GateKind::H, vec![q], vec![], vec![]));
            raw_ops.push(HirCircuit::hir_rep(GateKind::RX, vec![q], vec![], vec![0.3 * PI]));
            raw_ops.push(HirCircuit::hir_rep(GateKind::RZ, vec![q], vec![], vec![0.7 * PI]));
        }
        for q in 0..(n - 1) {
            raw_ops.push(HirCircuit::hir_rep(GateKind::CX, vec![q + 1], vec![q], vec![]));
            raw_ops.push(HirCircuit::hir_rep(GateKind::RY, vec![q], vec![], vec![0.5 * PI]));
            raw_ops.push(HirCircuit::hir_rep(GateKind::CX, vec![q + 1], vec![q], vec![]));
        }

        let sv_unopt = StateVector::new_zero(n);
        let mut backend_unopt = Backend::new(sv_unopt);
        execute(raw_ops.clone(), &mut backend_unopt);
        backend_unopt.get_state_mut().canonicalize();

        let fused_ops = passmanager(raw_ops, n);
        let sv_opt = StateVector::new_zero(n);
        let mut backend_opt = Backend::new(sv_opt);
        execute(fused_ops, &mut backend_opt);
        backend_opt.get_state_mut().canonicalize();

        let fid = backend_unopt.get_state().fidelity(backend_opt.get_state());
        assert!(fid >= 0.9999999999, "Fidelity was {}", fid);
    }

    #[test]
    fn test_json_dto_circuit_bell_state() {
        use crate::circuit::quantum_circuit::QuantumCircuit;

        let json_str = r#"{
            "version": 1,
            "num_qubits": 2,
            "ops": [
                { "op": "h", "targets": [0] },
                { "op": "cx", "controls": [0], "targets": [1] },
                { "op": "measure", "qubit": 0, "cbit": 0 },
                { "op": "measure", "qubit": 1, "cbit": 1 }
            ]
        }"#;

        let qc = QuantumCircuit::from_json(json_str).expect("Failed to parse Bell state JSON circuit");
        assert_eq!(qc.num_qubits, 2);
        assert_eq!(qc.ops.len(), 4);

        let res = qc.simulate(0);
        let prob_00 = res.amplitudes[0].probability;
        let prob_01 = res.amplitudes[1].probability;
        let prob_10 = res.amplitudes[2].probability;
        let prob_11 = res.amplitudes[3].probability;

        assert!((prob_00 - 0.5).abs() < 1e-10);
        assert!(prob_01 < 1e-10);
        assert!(prob_10 < 1e-10);
        assert!((prob_11 - 0.5).abs() < 1e-10);
    }

    #[test]
    fn test_json_ir_circuit_roundtrip() {
        use crate::circuit::quantum_circuit::QuantumCircuit;

        let mut qc = QuantumCircuit::new(3);
        qc.h(0).cx(0, 1).rx(2, 0.5 * PI).cz(1, 2).swap(0, 2);

        let json_str = qc.to_json();
        let loaded = QuantumCircuit::from_json(&json_str).expect("Failed to reload circuit from IR JSON");

        let res1 = qc.simulate(0);
        let res2 = loaded.simulate(0);

        for i in 0..8 {
            assert!((res1.amplitudes[i].real - res2.amplitudes[i].real).abs() < 1e-12);
            assert!((res1.amplitudes[i].imag - res2.amplitudes[i].imag).abs() < 1e-12);
        }
    }

    #[test]
    fn test_json_aliases_and_rotations() {
        use crate::circuit::quantum_circuit::QuantumCircuit;

        let json_str = r#"{
            "num_qubits": 3,
            "ops": [
                { "op": "h", "target": 0 },
                { "op": "x", "target": 1 },
                { "op": "cnot", "control": 0, "target": 2 },
                { "op": "rz", "target": 0, "theta": 1.5707963267948966 },
                { "op": "fredkin", "control": 1, "targets": [0, 2] }
            ]
        }"#;

        let qc = QuantumCircuit::from_json(json_str).expect("Failed to parse flexible JSON format");
        assert_eq!(qc.num_qubits, 3);
        let res = qc.simulate(0);
        let total_prob: f64 = res.amplitudes.iter().map(|a| a.probability).sum();
        assert!((total_prob - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_json_invalid_diagnostics() {
        use crate::circuit::quantum_circuit::QuantumCircuit;

        let json_str = r#"{
            "version": 1,
            "num_qubits": 2,
            "ops": [
                { "op": "h", "targets": [5] }
            ]
        }"#;

        let result = QuantumCircuit::from_json(json_str);
        assert!(result.is_err());
        let err = result.err().unwrap();
        assert!(err.contains("E005"));
    }

    #[test]
    fn test_density_matrix_partial_trace() {
        use crate::circuit::quantum_circuit::QuantumCircuit;

        let mut qc = QuantumCircuit::new(3);
        qc.h(0).cx(0, 1).cx(1, 2);

        let dm_res = qc.simulate_dm(Some(1));
        assert_eq!(dm_res.num_qubits, 2);
        assert_eq!(dm_res.dimension, 4);

        let trace: f64 = (0..4).map(|i| dm_res.matrix_real[i][i]).sum();
        assert!((trace - 1.0).abs() < 1e-10);

        assert!((dm_res.matrix_real[0][0] - 0.5).abs() < 1e-10);
        assert!((dm_res.matrix_real[3][3] - 0.5).abs() < 1e-10);
        assert!(dm_res.matrix_real[1][1].abs() < 1e-10);
        assert!(dm_res.matrix_real[2][2].abs() < 1e-10);
    }

    #[test]
    fn test_noise_depolarizing_purity_decay() {
        use crate::circuit::quantum_circuit::QuantumCircuit;
        use crate::noise::noise_model::NoiseModel;

        let mut qc = QuantumCircuit::new(1);
        qc.h(0);

        let p = 0.3;
        let mut noise = NoiseModel::new();
        noise.add_all_qubit_depolarizing(p);

        let res = qc.simulate_dm_noisy(&noise, None);

        let expected_coherence = 0.5 * (1.0 - (4.0 / 3.0) * p);
        assert!((res.matrix_real[0][0] - 0.5).abs() < 1e-10);
        assert!((res.matrix_real[1][1] - 0.5).abs() < 1e-10);
        assert!((res.matrix_real[0][1] - expected_coherence).abs() < 1e-10);

        let purity = res.matrix_real[0][0].powi(2)
            + res.matrix_real[1][1].powi(2)
            + 2.0 * res.matrix_real[0][1].powi(2);
        let expected_purity = 0.5 + 0.5 * (1.0 - (4.0 / 3.0) * p).powi(2);
        assert!((purity - expected_purity).abs() < 1e-10);
    }

    #[test]
    fn test_noise_amplitude_damping() {
        use crate::circuit::quantum_circuit::QuantumCircuit;
        use crate::noise::noise_model::NoiseModel;

        let mut qc = QuantumCircuit::new(1);
        qc.x(0);

        let gamma = 0.25;
        let mut noise = NoiseModel::new();
        noise.add_all_qubit_amplitude_damping(gamma);

        let res = qc.simulate_dm_noisy(&noise, None);

        assert!((res.matrix_real[0][0] - gamma).abs() < 1e-10);
        assert!((res.matrix_real[1][1] - (1.0 - gamma)).abs() < 1e-10);
        assert!(res.matrix_real[0][1].abs() < 1e-10);
    }

    #[test]
    fn test_noise_phase_damping_coherence_decay() {
        use crate::circuit::quantum_circuit::QuantumCircuit;
        use crate::noise::noise_model::NoiseModel;

        let mut qc = QuantumCircuit::new(1);
        qc.h(0);

        let lambda = 0.36;
        let mut noise = NoiseModel::new();
        noise.add_all_qubit_phase_damping(lambda);

        let res = qc.simulate_dm_noisy(&noise, None);

        assert!((res.matrix_real[0][0] - 0.5).abs() < 1e-10);
        assert!((res.matrix_real[1][1] - 0.5).abs() < 1e-10);
        let expected_coherence = 0.5 * (1.0 - lambda).sqrt();
        assert!((res.matrix_real[0][1] - expected_coherence).abs() < 1e-10);
    }

    #[test]
    fn test_noise_2q_depolarizing() {
        use crate::circuit::quantum_circuit::QuantumCircuit;
        use crate::noise::noise_model::NoiseModel;

        let mut qc = QuantumCircuit::new(2);
        qc.h(0).cx(0, 1);

        let p2 = 0.15;
        let mut noise = NoiseModel::new();
        noise.add_all_qubit_depolarizing_2q(p2);

        let res = qc.simulate_dm_noisy(&noise, None);

        let trace: f64 = (0..4).map(|i| res.matrix_real[i][i]).sum();
        assert!((trace - 1.0).abs() < 1e-10);

        assert!(res.matrix_real[0][3] > 0.0);
        assert!(res.matrix_real[0][3] < 0.5);
    }

    #[test]
    fn test_noise_readout_error_distribution() {
        use crate::circuit::quantum_circuit::QuantumCircuit;
        use crate::noise::noise_model::NoiseModel;

        let mut qc = QuantumCircuit::new(1);

        qc.i(0);

        let mut noise = NoiseModel::new();

        noise.add_readout_error(0.0, 0.10);

        let shots = 10000;
        let res = qc.simulate_noisy(&noise, shots);
        let counts = res.counts.expect("Expected counts");
        let count_1 = counts.get("1").copied().unwrap_or(0);
        let freq_1 = count_1 as f64 / shots as f64;

        assert!((freq_1 - 0.10).abs() < 0.03, "Frequency of 1 was {}", freq_1);
    }

    #[test]
    fn test_noise_monte_carlo_trajectory_convergence() {
        use crate::circuit::quantum_circuit::QuantumCircuit;
        use crate::noise::noise_model::NoiseModel;

        let mut qc = QuantumCircuit::new(2);
        qc.h(0).cx(0, 1);

        let mut noise = NoiseModel::new();
        noise.add_all_qubit_depolarizing(0.05);
        noise.add_all_qubit_depolarizing_2q(0.10);

        let dm_res = qc.simulate_dm_noisy(&noise, None);
        let shots = 8000;
        let sv_res = qc.simulate_noisy(&noise, shots);
        let counts = sv_res.counts.expect("Expected counts");

        let p00_dm = dm_res.matrix_real[0][0];
        let p11_dm = dm_res.matrix_real[3][3];

        let p00_mc = counts.get("00").copied().unwrap_or(0) as f64 / shots as f64;
        let p11_mc = counts.get("11").copied().unwrap_or(0) as f64 / shots as f64;

        assert!((p00_dm - p00_mc).abs() < 0.035, "DM p00: {}, MC p00: {}", p00_dm, p00_mc);
        assert!((p11_dm - p11_mc).abs() < 0.035, "DM p11: {}, MC p11: {}", p11_dm, p11_mc);
    }

    #[test]
    fn test_noise_model_json_roundtrip() {
        use crate::noise::noise_model::NoiseModel;

        let mut noise = NoiseModel::new();
        noise.add_all_qubit_depolarizing(0.02);
        noise.add_all_qubit_depolarizing_2q(0.04);
        noise.add_readout_error(0.01, 0.02);

        let json_str = serde_json::to_string_pretty(&noise).expect("Failed to serialize noise model");
        let loaded = NoiseModel::from_json(&json_str).expect("Failed to deserialize noise model");

        assert_eq!(loaded.all_1q.len(), 1);
        assert_eq!(loaded.all_2q.len(), 1);
        assert!(loaded.default_readout.is_some());
        assert_eq!(loaded.default_readout.unwrap().p0_given_1, 0.01);
        assert_eq!(loaded.default_readout.unwrap().p1_given_0, 0.02);
    }

    #[test]
    fn test_user_bell_state_circuit_code() {
        use crate::QuantumCircuit;

        let mut qc = QuantumCircuit::new(2);
        qc.h(0).cx(0, 1);
        qc.draw();
        let res = qc.simulate(1000);
        let display_str = res.to_display_string();
        assert!(display_str.contains("Quantum Statevector Simulation"));
        assert!(display_str.contains("|00>"));
        assert!(display_str.contains("|11>"));
    }

    #[test]
    fn test_analytical_vs_kraus_exact_equivalence() {
        use crate::cpu::density_matrix::density_matrix::DensityMatrix;
        use crate::noise::channel::{KrausChannel1Q, KrausChannel2Q};
        use crate::cpu::state_vector::statevector::StateVector;

        let mut sv = StateVector::new_zero(3);
        sv.apply_h(0);
        sv.apply_rx(1, 0.7);
        sv.apply_cnot(&[0], 1);
        sv.apply_ry(2, 1.2);
        sv.apply_cnot(&[1], 2);

        let initial_dm = DensityMatrix::pure_state(&sv);

        let p_depol = 0.12;
        let ch_1q = KrausChannel1Q::depolarizing(p_depol);
        let mut dm_kraus = initial_dm.clone();
        dm_kraus.apply_kraus_1q(1, &ch_1q);

        let mut dm_fast = initial_dm.clone();
        dm_fast.apply_depolarizing_1q_fast(1, p_depol);

        for i in 0..dm_kraus.data.len() {
            let diff = (dm_kraus.data[i] - dm_fast.data[i]).norm();
            assert!(diff < 1e-12, "1Q Depol mismatch at {}: kraus={:?}, fast={:?}", i, dm_kraus.data[i], dm_fast.data[i]);
        }

        let gamma = 0.08;
        let ch_ad = KrausChannel1Q::amplitude_damping(gamma);
        let mut dm_ad_kraus = initial_dm.clone();
        dm_ad_kraus.apply_kraus_1q(0, &ch_ad);

        let mut dm_ad_fast = initial_dm.clone();
        dm_ad_fast.apply_amplitude_damping_1q_fast(0, gamma);

        for i in 0..dm_ad_kraus.data.len() {
            let diff = (dm_ad_kraus.data[i] - dm_ad_fast.data[i]).norm();
            assert!(diff < 1e-12, "1Q AD mismatch at {}: kraus={:?}, fast={:?}", i, dm_ad_kraus.data[i], dm_ad_fast.data[i]);
        }

        let lambda = 0.15;
        let ch_pd = KrausChannel1Q::phase_damping(lambda);
        let mut dm_pd_kraus = initial_dm.clone();
        dm_pd_kraus.apply_kraus_1q(2, &ch_pd);

        let mut dm_pd_fast = initial_dm.clone();
        dm_pd_fast.apply_phase_damping_1q_fast(2, lambda);

        for i in 0..dm_pd_kraus.data.len() {
            let diff = (dm_pd_kraus.data[i] - dm_pd_fast.data[i]).norm();
            assert!(diff < 1e-12, "1Q PD mismatch at {}: kraus={:?}, fast={:?}", i, dm_pd_kraus.data[i], dm_pd_fast.data[i]);
        }

        let p_bf = 0.05;
        let ch_bf = KrausChannel1Q::bit_flip(p_bf);
        let mut dm_bf_kraus = initial_dm.clone();
        dm_bf_kraus.apply_kraus_1q(1, &ch_bf);

        let mut dm_bf_fast = initial_dm.clone();
        dm_bf_fast.apply_bit_flip_1q_fast(1, p_bf);

        for i in 0..dm_bf_kraus.data.len() {
            let diff = (dm_bf_kraus.data[i] - dm_bf_fast.data[i]).norm();
            assert!(diff < 1e-12, "1Q BitFlip mismatch at {}: kraus={:?}, fast={:?}", i, dm_bf_kraus.data[i], dm_bf_fast.data[i]);
        }

        let p_pf = 0.07;
        let ch_pf = KrausChannel1Q::phase_flip(p_pf);
        let mut dm_pf_kraus = initial_dm.clone();
        dm_pf_kraus.apply_kraus_1q(0, &ch_pf);

        let mut dm_pf_fast = initial_dm.clone();
        dm_pf_fast.apply_phase_flip_1q_fast(0, p_pf);

        for i in 0..dm_pf_kraus.data.len() {
            let diff = (dm_pf_kraus.data[i] - dm_pf_fast.data[i]).norm();
            assert!(diff < 1e-12, "1Q PhaseFlip mismatch at {}: kraus={:?}, fast={:?}", i, dm_pf_kraus.data[i], dm_pf_fast.data[i]);
        }

        let p_2q = 0.09;
        let ch_2q = KrausChannel2Q::depolarizing_2q(p_2q);
        let mut dm_2q_kraus = initial_dm.clone();
        dm_2q_kraus.apply_kraus_2q(0, 2, &ch_2q);

        let mut dm_2q_fast = initial_dm.clone();
        dm_2q_fast.apply_depolarizing_2q_fast(0, 2, p_2q);

        for i in 0..dm_2q_kraus.data.len() {
            let diff = (dm_2q_kraus.data[i] - dm_2q_fast.data[i]).norm();
            assert!(diff < 1e-12, "2Q Depol mismatch at {}: kraus={:?}, fast={:?}", i, dm_2q_kraus.data[i], dm_2q_fast.data[i]);
        }
    }

    #[test]
    fn test_dm_2q_ghz() {
        use crate::cpu::density_matrix::density_matrix::DensityMatrix;
        let mut ops = Vec::new();
        ops.push(HirCircuit::hir_rep(GateKind::H, vec![0], vec![], vec![]));
        ops.push(HirCircuit::hir_rep(GateKind::CX, vec![1], vec![0], vec![]));

        let opt_ops = passmanager(ops, 2);

        let mut sv_be = Backend::new(StateVector::new_zero(2));
        execute(opt_ops.clone(), &mut sv_be);

        let mut dm_be = Backend::new(DensityMatrix::new_zero(2));
        execute(opt_ops, &mut dm_be);

        let fid = dm_be.get_state().fidelity_with_state(sv_be.get_state());
        assert!((fid - 1.0).abs() < 1e-10, "GHZ DM vs SV fidelity was {}", fid);

        let dm = dm_be.get_state();
        assert!((dm.data[0 * 4 + 0].re - 0.5).abs() < 1e-10);
        assert!((dm.data[0 * 4 + 3].re - 0.5).abs() < 1e-10);
        assert!((dm.data[3 * 4 + 0].re - 0.5).abs() < 1e-10);
        assert!((dm.data[3 * 4 + 3].re - 0.5).abs() < 1e-10);
    }

    #[test]
    fn test_dm_2q_qft_equal_superposition() {
        use crate::cpu::density_matrix::density_matrix::DensityMatrix;
        let n = 2;
        let mut circuit = Vec::new();

        for i in 0..n {
            circuit.push(HirCircuit::hir_rep(GateKind::H, vec![i], vec![], vec![]));
            for j in (i + 1)..n {
                let k = (j - i) + 1;
                let theta = 2.0 * PI / (1_u64 << k) as f64;
                circuit.push(HirCircuit::hir_rep(GateKind::RZ, vec![i], vec![], vec![theta / 2.0]));
                circuit.push(HirCircuit::hir_rep(GateKind::RZ, vec![j], vec![], vec![theta / 2.0]));
                circuit.push(HirCircuit::hir_rep(GateKind::CX, vec![j], vec![i], vec![]));
                circuit.push(HirCircuit::hir_rep(GateKind::RZ, vec![j], vec![], vec![-theta / 2.0]));
                circuit.push(HirCircuit::hir_rep(GateKind::CX, vec![j], vec![i], vec![]));
            }
        }
        circuit.push(HirCircuit::hir_rep(GateKind::SWAP, vec![0, 1], vec![], vec![]));

        let opt_ops = passmanager(circuit, n);

        let mut sv_be = Backend::new(StateVector::new_zero(n));
        execute(opt_ops.clone(), &mut sv_be);

        let mut dm_be = Backend::new(DensityMatrix::new_zero(n));
        execute(opt_ops, &mut dm_be);

        let fid = dm_be.get_state().fidelity_with_state(sv_be.get_state());
        assert!((fid - 1.0).abs() < 1e-10, "2Q QFT DM vs SV fidelity was {}", fid);

        let dm = dm_be.get_state();
        for r in 0..4 {
            for c in 0..4 {
                let val = dm.data[r * 4 + c];
                assert!(
                    (val.re - 0.25).abs() < 1e-10 && val.im.abs() < 1e-10,
                    "DM entry [{}, {}] = {:?}, expected 0.25",
                    r, c, val
                );
            }
        }
    }

    #[test]
    fn test_dm_4q_qft_sv_vs_dm_fidelity() {
        use crate::cpu::density_matrix::density_matrix::DensityMatrix;
        let n = 4;
        let mut circuit = Vec::new();

        for i in 0..n {
            circuit.push(HirCircuit::hir_rep(GateKind::H, vec![i], vec![], vec![]));
            for j in (i + 1)..n {
                let k = (j - i) + 1;
                let theta = 2.0 * PI / (1_u64 << k) as f64;
                circuit.push(HirCircuit::hir_rep(GateKind::RZ, vec![i], vec![], vec![theta / 2.0]));
                circuit.push(HirCircuit::hir_rep(GateKind::RZ, vec![j], vec![], vec![theta / 2.0]));
                circuit.push(HirCircuit::hir_rep(GateKind::CX, vec![j], vec![i], vec![]));
                circuit.push(HirCircuit::hir_rep(GateKind::RZ, vec![j], vec![], vec![-theta / 2.0]));
                circuit.push(HirCircuit::hir_rep(GateKind::CX, vec![j], vec![i], vec![]));
            }
        }
        let mut i = 0;
        let mut j = n - 1;
        while i < j {
            circuit.push(HirCircuit::hir_rep(GateKind::SWAP, vec![i, j], vec![], vec![]));
            i += 1;
            j -= 1;
        }

        let opt_ops = passmanager(circuit, n);

        let mut sv_be = Backend::new(StateVector::new_zero(n));
        execute(opt_ops.clone(), &mut sv_be);

        let mut dm_be = Backend::new(DensityMatrix::new_zero(n));
        execute(opt_ops, &mut dm_be);

        let fid = dm_be.get_state().fidelity_with_state(sv_be.get_state());
        assert!((fid - 1.0).abs() < 1e-10, "4Q QFT DM vs SV fidelity was {}", fid);
    }

    #[test]
    fn test_dm_rqc_sv_vs_dm_fidelity() {
        use crate::cpu::density_matrix::density_matrix::DensityMatrix;
        let n = 4;
        let depth = 3;
        let mut circuit = Vec::new();

        let gate_choices = [GateKind::H, GateKind::RX, GateKind::RY, GateKind::RZ, GateKind::T];
        let mut seed: u64 = 42;
        let mut next_f64 = || -> f64 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 11) as f64) / ((1_u64 << 53) as f64)
        };

        for d in 0..depth {
            for q in 0..n {
                let g = gate_choices[(next_f64() * 5.0) as usize % 5];
                match g {
                    GateKind::RX | GateKind::RY | GateKind::RZ => {
                        let theta = next_f64() * 2.0 * PI;
                        circuit.push(HirCircuit::hir_rep(g, vec![q], vec![], vec![theta]));
                    }
                    _ => {
                        circuit.push(HirCircuit::hir_rep(g, vec![q], vec![], vec![]));
                    }
                }
            }
            let start = if d % 2 == 0 { 0 } else { 1 };
            let mut q = start;
            while q + 1 < n {
                circuit.push(HirCircuit::hir_rep(GateKind::CX, vec![q + 1], vec![q], vec![]));
                q += 2;
            }
        }

        let opt_ops = passmanager(circuit, n);

        let mut sv_be = Backend::new(StateVector::new_zero(n));
        execute(opt_ops.clone(), &mut sv_be);

        let mut dm_be = Backend::new(DensityMatrix::new_zero(n));
        execute(opt_ops, &mut dm_be);

        let fid = dm_be.get_state().fidelity_with_state(sv_be.get_state());
        assert!((fid - 1.0).abs() < 1e-10, "4Q RQC DM vs SV fidelity was {}", fid);
    }

    #[test]
    fn test_dm_hea_sv_vs_dm_fidelity() {
        use crate::cpu::density_matrix::density_matrix::DensityMatrix;
        let n = 4;
        let depth = 3;
        let mut circuit = Vec::new();

        let mut seed: u64 = 1337;
        let mut next_f64 = || -> f64 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 11) as f64) / ((1_u64 << 53) as f64)
        };

        for _d in 0..depth {
            for q in 0..n {
                let theta_y = next_f64() * 2.0 * PI;
                let theta_z = next_f64() * 2.0 * PI;
                circuit.push(HirCircuit::hir_rep(GateKind::RY, vec![q], vec![], vec![theta_y]));
                circuit.push(HirCircuit::hir_rep(GateKind::RZ, vec![q], vec![], vec![theta_z]));
            }
            for q in 0..(n - 1) {
                circuit.push(HirCircuit::hir_rep(GateKind::CX, vec![q + 1], vec![q], vec![]));
            }
        }
        for q in 0..n {
            let theta_y = next_f64() * 2.0 * PI;
            circuit.push(HirCircuit::hir_rep(GateKind::RY, vec![q], vec![], vec![theta_y]));
        }

        let opt_ops = passmanager(circuit, n);

        let mut sv_be = Backend::new(StateVector::new_zero(n));
        execute(opt_ops.clone(), &mut sv_be);

        let mut dm_be = Backend::new(DensityMatrix::new_zero(n));
        execute(opt_ops, &mut dm_be);

        let fid = dm_be.get_state().fidelity_with_state(sv_be.get_state());
        assert!((fid - 1.0).abs() < 1e-10, "4Q HEA DM vs SV fidelity was {}", fid);
    }

    #[test]
    fn test_fidelity_pure_states() {
        let mut plus = StateVector::new_zero(1);
        plus.apply_h(0);
        let zero = StateVector::new_zero(1);
        let mut one = StateVector::new_zero(1);
        one.apply_x(0);
        assert!((plus.fidelity(&plus) - 1.0).abs() < 1e-12);
        assert!(zero.fidelity(&one).abs() < 1e-12);
        assert!((plus.fidelity(&zero) - 0.5).abs() < 1e-12);
    }

    #[test]
    fn test_fidelity_ignores_global_phase() {
        let mut psi = StateVector::new_zero(2);
        psi.apply_h(0);
        let mut phi = psi.clone();
        for a in phi.amplitude.iter_mut() {
            *a = -*a;
        }
        assert!((psi.fidelity(&phi) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn test_fidelity_follows_virtual_swap() {
        let mut a = StateVector::new_zero(2);
        a.apply_x(0);
        a.virtual_swap(0, 1);
        let mut b = StateVector::new_zero(2);
        b.apply_x(1);
        assert!((a.fidelity(&b) - 1.0).abs() < 1e-12);
        assert!((b.fidelity(&a) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn test_dm_fidelity_mixed_state() {
        use crate::cpu::density_matrix::density_matrix::DensityMatrix;

        let mut rho = DensityMatrix::new_zero(1);
        rho.data[0] = Complex::new(0.5, 0.0);
        rho.data[3] = Complex::new(0.5, 0.0);
        let zero = StateVector::new_zero(1);
        assert!((rho.fidelity_with_state(&zero) - 0.5).abs() < 1e-12);
    }

    #[test]
    fn test_result_fidelity_ideal_vs_noisy() {
        use crate::circuit::quantum_circuit::QuantumCircuit;
        use crate::noise::noise_model::NoiseModel;

        let mut qc = QuantumCircuit::new(1);
        qc.h(0);
        let ideal = qc.simulate(0);
        assert!((ideal.fidelity(&ideal) - 1.0).abs() < 1e-12);

        let clean = qc.simulate_dm(None);
        assert!((clean.fidelity_with_state(&ideal) - 1.0).abs() < 1e-10);

        let p = 0.3;
        let mut noise = NoiseModel::new();
        noise.add_all_qubit_depolarizing(p);
        let noisy = qc.simulate_dm_noisy(&noise, None);
        let expected = 1.0 - 2.0 * p / 3.0;
        assert!(
            (noisy.fidelity_with_state(&ideal) - expected).abs() < 1e-10,
            "noisy fidelity was {}",
            noisy.fidelity_with_state(&ideal)
        );
    }

    #[test]
    fn test_result_fidelity_with_nonzero_amplitude_list() {
        use crate::backends::sim_backend::{AmplitudeOutput, SimOptions};
        use crate::circuit::quantum_circuit::QuantumCircuit;

        let mut qc = QuantumCircuit::new(2);
        qc.h(0);
        let full = qc.simulate(0);
        let sparse = qc.simulate_with(0, &SimOptions::new().amplitudes(AmplitudeOutput::NonZero));
        assert_eq!(sparse.amplitudes.len(), 2);
        assert!((full.fidelity(&sparse) - 1.0).abs() < 1e-12);

        let mut other = QuantumCircuit::new(2);
        other.h(1);
        let other_sparse = other.simulate_with(0, &SimOptions::new().amplitudes(AmplitudeOutput::NonZero));

        assert!((sparse.fidelity(&other_sparse) - 0.25).abs() < 1e-12);
    }

    #[test]
    #[should_panic(expected = "has no amplitude list")]
    fn test_result_fidelity_needs_amplitudes() {
        use crate::backends::sim_backend::{AmplitudeOutput, SimOptions};
        use crate::circuit::quantum_circuit::QuantumCircuit;

        let mut qc = QuantumCircuit::new(1);
        qc.h(0);
        let none = qc.simulate_with(0, &SimOptions::new().amplitudes(AmplitudeOutput::None));
        none.fidelity(&qc.simulate(0));
    }
}
