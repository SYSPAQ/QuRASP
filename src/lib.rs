pub mod backend;
pub mod backends;
pub mod circuit;
pub mod density_matrix;
pub mod execution;
pub mod frontend;
pub mod gates;
pub mod ir;
pub mod measurement;
pub mod noise;
pub mod pass_manager;
pub mod qft;
pub mod representation;
pub mod state_vector;
pub mod mps;

pub use backends::{DensityMatrixSimResult, StateVectorSimResult};
pub use circuit::quantum_circuit::QuantumCircuit;
pub use noise::noise_model::NoiseModel;

pub fn add(left: u64, right: u64) -> u64 {
    left + right
}

#[cfg(test)]
mod tests {
    use crate::backend::backend::{Backend, QuantumState};
    use crate::execution::execution::execute;
    use crate::ir::hir::{GateKind, HirCircuit};
    use crate::pass_manager::passmanager::passmanager;
    use crate::state_vector::statevector::StateVector;
    use num_complex::Complex;
    use std::f64::consts::{FRAC_1_SQRT_2, PI};

    fn state_fidelity(a: &[Complex<f64>], b: &[Complex<f64>]) -> f64 {
        assert_eq!(a.len(), b.len());
        let mut inner_prod = Complex::new(0.0, 0.0);
        for i in 0..a.len() {
            inner_prod += a[i].conj() * b[i];
        }
        inner_prod.norm_sqr()
    }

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
        let mut sv = StateVector::from_basis_states(2, vec![1]); // |01>
        sv.apply_swap(&[0, 1]);
        sv.canonicalize();
        assert!((sv.amplitude[2].re - 1.0).abs() < 1e-12); // becomes |10>
        assert!((sv.amplitude[1].re).abs() < 1e-12);
    }

    #[test]
    fn test_specialized_diagonal_gates() {
        let mut sv = StateVector::new_zero(2);
        sv.apply_h(0);
        sv.apply_h(1);
        // |++> = 0.5(|00> + |01> + |10> + |11>)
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
            raw_ops.push(HirCircuit::hir_rep(
                GateKind::RX,
                vec![q],
                vec![],
                vec![0.3 * PI],
            ));
            raw_ops.push(HirCircuit::hir_rep(
                GateKind::RZ,
                vec![q],
                vec![],
                vec![0.7 * PI],
            ));
        }
        for q in 0..(n - 1) {
            raw_ops.push(HirCircuit::hir_rep(
                GateKind::CX,
                vec![q + 1],
                vec![q],
                vec![],
            ));
            raw_ops.push(HirCircuit::hir_rep(
                GateKind::RY,
                vec![q],
                vec![],
                vec![0.5 * PI],
            ));
            raw_ops.push(HirCircuit::hir_rep(
                GateKind::CX,
                vec![q + 1],
                vec![q],
                vec![],
            ));
        }

        // Run unoptimized
        let sv_unopt = StateVector::new_zero(n);
        let mut backend_unopt = Backend::new(sv_unopt);
        execute(raw_ops.clone(), &mut backend_unopt);
        backend_unopt.get_state_mut().canonicalize();

        // Run optimized through passmanager (gate fusion enabled)
        let fused_ops = passmanager(raw_ops, n);
        let sv_opt = StateVector::new_zero(n);
        let mut backend_opt = Backend::new(sv_opt);
        execute(fused_ops, &mut backend_opt);
        backend_opt.get_state_mut().canonicalize();

        let fid = state_fidelity(
            &backend_unopt.get_state().amplitude,
            &backend_opt.get_state().amplitude,
        );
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

        let qc =
            QuantumCircuit::from_json(json_str).expect("Failed to parse Bell state JSON circuit");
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
        let loaded =
            QuantumCircuit::from_json(&json_str).expect("Failed to reload circuit from IR JSON");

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
        assert!(err.contains("E005")); // Out of range qubit error code
    }

    #[test]
    fn test_density_matrix_partial_trace() {
        use crate::circuit::quantum_circuit::QuantumCircuit;

        // Create 3-qubit GHZ state
        let mut qc = QuantumCircuit::new(3);
        qc.h(0).cx(0, 1).cx(1, 2);

        // Trace out qubit 1 (leaves a 2-qubit reduced density matrix)
        let dm_res = qc.simulate_dm(Some(1));
        assert_eq!(dm_res.num_qubits, 2);
        assert_eq!(dm_res.dimension, 4);

        // Trace of reduced density matrix must be 1.0
        let trace: f64 = (0..4).map(|i| dm_res.matrix_real[i][i]).sum();
        assert!((trace - 1.0).abs() < 1e-10);

        // Tracing qubit 1 of GHZ state (|000> + |111>)/sqrt(2) leaves:
        // 0.5 |00><00| + 0.5 |11><11| on qubits 0 and 2 (indices 0 and 3 in 2Q space)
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
        // Depolarizing channel: E(rho) = (1-p)rho + (p/3)(X rho X + Y rho Y + Z rho Z) = (1 - 4p/3)rho + (4p/3)(I/2)
        // For |+><+|: rho_00 = 0.5, rho_11 = 0.5, rho_01 = 0.5 * (1 - 4p/3) = 0.5 * (1 - 0.4) = 0.30
        let expected_coherence = 0.5 * (1.0 - (4.0 / 3.0) * p);
        assert!((res.matrix_real[0][0] - 0.5).abs() < 1e-10);
        assert!((res.matrix_real[1][1] - 0.5).abs() < 1e-10);
        assert!((res.matrix_real[0][1] - expected_coherence).abs() < 1e-10);

        // Purity = Tr(rho^2) = 0.5^2 + 0.5^2 + 2 * (0.3)^2 = 0.5 + 0.18 = 0.68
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
        qc.x(0); // Prepare |1>

        let gamma = 0.25;
        let mut noise = NoiseModel::new();
        noise.add_all_qubit_amplitude_damping(gamma);

        let res = qc.simulate_dm_noisy(&noise, None);
        // |1> relaxes to |0> with probability gamma
        // rho_00 = gamma = 0.25, rho_11 = 1 - gamma = 0.75
        assert!((res.matrix_real[0][0] - gamma).abs() < 1e-10);
        assert!((res.matrix_real[1][1] - (1.0 - gamma)).abs() < 1e-10);
        assert!(res.matrix_real[0][1].abs() < 1e-10);
    }

    #[test]
    fn test_noise_phase_damping_coherence_decay() {
        use crate::circuit::quantum_circuit::QuantumCircuit;
        use crate::noise::noise_model::NoiseModel;

        let mut qc = QuantumCircuit::new(1);
        qc.h(0); // Prepare |+>

        let lambda = 0.36;
        let mut noise = NoiseModel::new();
        noise.add_all_qubit_phase_damping(lambda);

        let res = qc.simulate_dm_noisy(&noise, None);
        // Diagonal populations remain 0.5, off-diagonal decays by sqrt(1-lambda) = 0.8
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
        qc.h(0).cx(0, 1); // Bell state

        let p2 = 0.15;
        let mut noise = NoiseModel::new();
        noise.add_all_qubit_depolarizing_2q(p2);

        let res = qc.simulate_dm_noisy(&noise, None);
        // Trace must be 1.0
        let trace: f64 = (0..4).map(|i| res.matrix_real[i][i]).sum();
        assert!((trace - 1.0).abs() < 1e-10);

        // Off-diagonal Bell coherence (between |00> and |11>) should decay
        assert!(res.matrix_real[0][3] > 0.0);
        assert!(res.matrix_real[0][3] < 0.5);
    }

    #[test]
    fn test_noise_readout_error_distribution() {
        use crate::circuit::quantum_circuit::QuantumCircuit;
        use crate::noise::noise_model::NoiseModel;

        let mut qc = QuantumCircuit::new(1);
        // Circuit leaves qubit in |0>
        qc.i(0);

        let mut noise = NoiseModel::new();
        // 10% chance to flip 0 -> 1 during readout
        noise.add_readout_error(0.0, 0.10);

        let shots = 10000;
        let res = qc.simulate_noisy(&noise, shots);
        let counts = res.counts.expect("Expected counts");
        let count_1 = counts.get("1").copied().unwrap_or(0);
        let freq_1 = count_1 as f64 / shots as f64;

        // Should be around 0.10 within 3 sigma (~ 0.03)
        assert!(
            (freq_1 - 0.10).abs() < 0.03,
            "Frequency of 1 was {}",
            freq_1
        );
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

        assert!(
            (p00_dm - p00_mc).abs() < 0.035,
            "DM p00: {}, MC p00: {}",
            p00_dm,
            p00_mc
        );
        assert!(
            (p11_dm - p11_mc).abs() < 0.035,
            "DM p11: {}, MC p11: {}",
            p11_dm,
            p11_mc
        );
    }

    #[test]
    fn test_noise_model_json_roundtrip() {
        use crate::noise::noise_model::NoiseModel;

        let mut noise = NoiseModel::new();
        noise.add_all_qubit_depolarizing(0.02);
        noise.add_all_qubit_depolarizing_2q(0.04);
        noise.add_readout_error(0.01, 0.02);

        let json_str =
            serde_json::to_string_pretty(&noise).expect("Failed to serialize noise model");
        let loaded = NoiseModel::from_json(&json_str).expect("Failed to deserialize noise model");

        assert!(loaded.all_1q.is_some());
        assert!(loaded.all_2q.is_some());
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
        use crate::density_matrix::density_matrix::DensityMatrix;
        use crate::noise::channel::{KrausChannel1Q, KrausChannel2Q};
        use crate::state_vector::statevector::StateVector;

        // Build a non-trivial 3-qubit state with superposition and entanglement
        let mut sv = StateVector::new_zero(3);
        sv.apply_h(0);
        sv.apply_rx(1, 0.7);
        sv.apply_cnot(&[0], 1);
        sv.apply_ry(2, 1.2);
        sv.apply_cnot(&[1], 2);

        let initial_dm = DensityMatrix::pure_state(&sv);

        // 1. Test 1Q Depolarizing Channel
        let p_depol = 0.12;
        let ch_1q = KrausChannel1Q::depolarizing(p_depol);
        let mut dm_kraus = initial_dm.clone();
        dm_kraus.apply_kraus_1q(1, &ch_1q);

        let mut dm_fast = initial_dm.clone();
        dm_fast.apply_depolarizing_1q_fast(1, p_depol);

        for i in 0..dm_kraus.data.len() {
            let diff = (dm_kraus.data[i] - dm_fast.data[i]).norm();
            assert!(
                diff < 1e-12,
                "1Q Depol mismatch at {}: kraus={:?}, fast={:?}",
                i,
                dm_kraus.data[i],
                dm_fast.data[i]
            );
        }

        // 2. Test 1Q Amplitude Damping Channel
        let gamma = 0.08;
        let ch_ad = KrausChannel1Q::amplitude_damping(gamma);
        let mut dm_ad_kraus = initial_dm.clone();
        dm_ad_kraus.apply_kraus_1q(0, &ch_ad);

        let mut dm_ad_fast = initial_dm.clone();
        dm_ad_fast.apply_amplitude_damping_1q_fast(0, gamma);

        for i in 0..dm_ad_kraus.data.len() {
            let diff = (dm_ad_kraus.data[i] - dm_ad_fast.data[i]).norm();
            assert!(
                diff < 1e-12,
                "1Q AD mismatch at {}: kraus={:?}, fast={:?}",
                i,
                dm_ad_kraus.data[i],
                dm_ad_fast.data[i]
            );
        }

        // 3. Test 1Q Phase Damping Channel
        let lambda = 0.15;
        let ch_pd = KrausChannel1Q::phase_damping(lambda);
        let mut dm_pd_kraus = initial_dm.clone();
        dm_pd_kraus.apply_kraus_1q(2, &ch_pd);

        let mut dm_pd_fast = initial_dm.clone();
        dm_pd_fast.apply_phase_damping_1q_fast(2, lambda);

        for i in 0..dm_pd_kraus.data.len() {
            let diff = (dm_pd_kraus.data[i] - dm_pd_fast.data[i]).norm();
            assert!(
                diff < 1e-12,
                "1Q PD mismatch at {}: kraus={:?}, fast={:?}",
                i,
                dm_pd_kraus.data[i],
                dm_pd_fast.data[i]
            );
        }

        // 4. Test 1Q Bit-Flip Channel
        let p_bf = 0.05;
        let ch_bf = KrausChannel1Q::bit_flip(p_bf);
        let mut dm_bf_kraus = initial_dm.clone();
        dm_bf_kraus.apply_kraus_1q(1, &ch_bf);

        let mut dm_bf_fast = initial_dm.clone();
        dm_bf_fast.apply_bit_flip_1q_fast(1, p_bf);

        for i in 0..dm_bf_kraus.data.len() {
            let diff = (dm_bf_kraus.data[i] - dm_bf_fast.data[i]).norm();
            assert!(
                diff < 1e-12,
                "1Q BitFlip mismatch at {}: kraus={:?}, fast={:?}",
                i,
                dm_bf_kraus.data[i],
                dm_bf_fast.data[i]
            );
        }

        // 5. Test 1Q Phase-Flip Channel
        let p_pf = 0.07;
        let ch_pf = KrausChannel1Q::phase_flip(p_pf);
        let mut dm_pf_kraus = initial_dm.clone();
        dm_pf_kraus.apply_kraus_1q(0, &ch_pf);

        let mut dm_pf_fast = initial_dm.clone();
        dm_pf_fast.apply_phase_flip_1q_fast(0, p_pf);

        for i in 0..dm_pf_kraus.data.len() {
            let diff = (dm_pf_kraus.data[i] - dm_pf_fast.data[i]).norm();
            assert!(
                diff < 1e-12,
                "1Q PhaseFlip mismatch at {}: kraus={:?}, fast={:?}",
                i,
                dm_pf_kraus.data[i],
                dm_pf_fast.data[i]
            );
        }

        // 6. Test 2Q Depolarizing Channel (16 Kraus operators vs O(4^N) in-place kernel)
        let p_2q = 0.09;
        let ch_2q = KrausChannel2Q::depolarizing_2q(p_2q);
        let mut dm_2q_kraus = initial_dm.clone();
        dm_2q_kraus.apply_kraus_2q(0, 2, &ch_2q);

        let mut dm_2q_fast = initial_dm.clone();
        dm_2q_fast.apply_depolarizing_2q_fast(0, 2, p_2q);

        for i in 0..dm_2q_kraus.data.len() {
            let diff = (dm_2q_kraus.data[i] - dm_2q_fast.data[i]).norm();
            assert!(
                diff < 1e-12,
                "2Q Depol mismatch at {}: kraus={:?}, fast={:?}",
                i,
                dm_2q_kraus.data[i],
                dm_2q_fast.data[i]
            );
        }
    }

    fn dm_sv_fidelity(
        dm: &crate::density_matrix::density_matrix::DensityMatrix,
        sv: &StateVector,
    ) -> f64 {
        let dim = 1usize << sv.n;
        let mut sum = Complex::new(0.0, 0.0);
        for r in 0..dim {
            for c in 0..dim {
                sum += dm.data[r * dim + c] * (sv.amplitude[r].conj() * sv.amplitude[c]);
            }
        }
        sum.re
    }

    #[test]
    fn test_dm_2q_ghz() {
        use crate::density_matrix::density_matrix::DensityMatrix;
        let mut ops = Vec::new();
        ops.push(HirCircuit::hir_rep(GateKind::H, vec![0], vec![], vec![]));
        ops.push(HirCircuit::hir_rep(GateKind::CX, vec![1], vec![0], vec![]));

        let opt_ops = passmanager(ops, 2);

        let mut sv_be = Backend::new(StateVector::new_zero(2));
        execute(opt_ops.clone(), &mut sv_be);

        let mut dm_be = Backend::new(DensityMatrix::new_zero(2));
        execute(opt_ops, &mut dm_be);

        let fid = dm_sv_fidelity(dm_be.get_state(), sv_be.get_state());
        assert!(
            (fid - 1.0).abs() < 1e-10,
            "GHZ DM vs SV fidelity was {}",
            fid
        );

        // GHZ density matrix entries: rho[0][0]=0.5, rho[0][3]=0.5, rho[3][0]=0.5, rho[3][3]=0.5
        let dm = dm_be.get_state();
        assert!((dm.data[0 * 4 + 0].re - 0.5).abs() < 1e-10);
        assert!((dm.data[0 * 4 + 3].re - 0.5).abs() < 1e-10);
        assert!((dm.data[3 * 4 + 0].re - 0.5).abs() < 1e-10);
        assert!((dm.data[3 * 4 + 3].re - 0.5).abs() < 1e-10);
    }

    #[test]
    fn test_dm_2q_qft_equal_superposition() {
        use crate::density_matrix::density_matrix::DensityMatrix;
        let n = 2;
        let mut circuit = Vec::new();

        for i in 0..n {
            circuit.push(HirCircuit::hir_rep(GateKind::H, vec![i], vec![], vec![]));
            for j in (i + 1)..n {
                let k = (j - i) + 1;
                let theta = 2.0 * PI / (1_u64 << k) as f64;
                circuit.push(HirCircuit::hir_rep(
                    GateKind::RZ,
                    vec![i],
                    vec![],
                    vec![theta / 2.0],
                ));
                circuit.push(HirCircuit::hir_rep(
                    GateKind::RZ,
                    vec![j],
                    vec![],
                    vec![theta / 2.0],
                ));
                circuit.push(HirCircuit::hir_rep(GateKind::CX, vec![j], vec![i], vec![]));
                circuit.push(HirCircuit::hir_rep(
                    GateKind::RZ,
                    vec![j],
                    vec![],
                    vec![-theta / 2.0],
                ));
                circuit.push(HirCircuit::hir_rep(GateKind::CX, vec![j], vec![i], vec![]));
            }
        }
        circuit.push(HirCircuit::hir_rep(
            GateKind::SWAP,
            vec![0, 1],
            vec![],
            vec![],
        ));

        let opt_ops = passmanager(circuit, n);

        let mut sv_be = Backend::new(StateVector::new_zero(n));
        execute(opt_ops.clone(), &mut sv_be);

        let mut dm_be = Backend::new(DensityMatrix::new_zero(n));
        execute(opt_ops, &mut dm_be);

        let fid = dm_sv_fidelity(dm_be.get_state(), sv_be.get_state());
        assert!(
            (fid - 1.0).abs() < 1e-10,
            "2Q QFT DM vs SV fidelity was {}",
            fid
        );

        // QFT on |00> produces equal superposition: rho_ij = 0.25 for all 16 entries
        let dm = dm_be.get_state();
        for r in 0..4 {
            for c in 0..4 {
                let val = dm.data[r * 4 + c];
                assert!(
                    (val.re - 0.25).abs() < 1e-10 && val.im.abs() < 1e-10,
                    "DM entry [{}, {}] = {:?}, expected 0.25",
                    r,
                    c,
                    val
                );
            }
        }
    }

    #[test]
    fn test_dm_4q_qft_sv_vs_dm_fidelity() {
        use crate::density_matrix::density_matrix::DensityMatrix;
        let n = 4;
        let mut circuit = Vec::new();

        for i in 0..n {
            circuit.push(HirCircuit::hir_rep(GateKind::H, vec![i], vec![], vec![]));
            for j in (i + 1)..n {
                let k = (j - i) + 1;
                let theta = 2.0 * PI / (1_u64 << k) as f64;
                circuit.push(HirCircuit::hir_rep(
                    GateKind::RZ,
                    vec![i],
                    vec![],
                    vec![theta / 2.0],
                ));
                circuit.push(HirCircuit::hir_rep(
                    GateKind::RZ,
                    vec![j],
                    vec![],
                    vec![theta / 2.0],
                ));
                circuit.push(HirCircuit::hir_rep(GateKind::CX, vec![j], vec![i], vec![]));
                circuit.push(HirCircuit::hir_rep(
                    GateKind::RZ,
                    vec![j],
                    vec![],
                    vec![-theta / 2.0],
                ));
                circuit.push(HirCircuit::hir_rep(GateKind::CX, vec![j], vec![i], vec![]));
            }
        }
        let mut i = 0;
        let mut j = n - 1;
        while i < j {
            circuit.push(HirCircuit::hir_rep(
                GateKind::SWAP,
                vec![i, j],
                vec![],
                vec![],
            ));
            i += 1;
            j -= 1;
        }

        let opt_ops = passmanager(circuit, n);

        let mut sv_be = Backend::new(StateVector::new_zero(n));
        execute(opt_ops.clone(), &mut sv_be);

        let mut dm_be = Backend::new(DensityMatrix::new_zero(n));
        execute(opt_ops, &mut dm_be);

        let fid = dm_sv_fidelity(dm_be.get_state(), sv_be.get_state());
        assert!(
            (fid - 1.0).abs() < 1e-10,
            "4Q QFT DM vs SV fidelity was {}",
            fid
        );
    }

    #[test]
    fn test_dm_rqc_sv_vs_dm_fidelity() {
        use crate::density_matrix::density_matrix::DensityMatrix;
        let n = 4;
        let depth = 3;
        let mut circuit = Vec::new();

        let gate_choices = [
            GateKind::H,
            GateKind::RX,
            GateKind::RY,
            GateKind::RZ,
            GateKind::T,
        ];
        let mut seed: u64 = 42;
        let mut next_f64 = || -> f64 {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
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
                circuit.push(HirCircuit::hir_rep(
                    GateKind::CX,
                    vec![q + 1],
                    vec![q],
                    vec![],
                ));
                q += 2;
            }
        }

        let opt_ops = passmanager(circuit, n);

        let mut sv_be = Backend::new(StateVector::new_zero(n));
        execute(opt_ops.clone(), &mut sv_be);

        let mut dm_be = Backend::new(DensityMatrix::new_zero(n));
        execute(opt_ops, &mut dm_be);

        let fid = dm_sv_fidelity(dm_be.get_state(), sv_be.get_state());
        assert!(
            (fid - 1.0).abs() < 1e-10,
            "4Q RQC DM vs SV fidelity was {}",
            fid
        );
    }

    #[test]
    fn test_dm_hea_sv_vs_dm_fidelity() {
        use crate::density_matrix::density_matrix::DensityMatrix;
        let n = 4;
        let depth = 3;
        let mut circuit = Vec::new();

        let mut seed: u64 = 1337;
        let mut next_f64 = || -> f64 {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 11) as f64) / ((1_u64 << 53) as f64)
        };

        for _d in 0..depth {
            for q in 0..n {
                let theta_y = next_f64() * 2.0 * PI;
                let theta_z = next_f64() * 2.0 * PI;
                circuit.push(HirCircuit::hir_rep(
                    GateKind::RY,
                    vec![q],
                    vec![],
                    vec![theta_y],
                ));
                circuit.push(HirCircuit::hir_rep(
                    GateKind::RZ,
                    vec![q],
                    vec![],
                    vec![theta_z],
                ));
            }
            for q in 0..(n - 1) {
                circuit.push(HirCircuit::hir_rep(
                    GateKind::CX,
                    vec![q + 1],
                    vec![q],
                    vec![],
                ));
            }
        }
        for q in 0..n {
            let theta_y = next_f64() * 2.0 * PI;
            circuit.push(HirCircuit::hir_rep(
                GateKind::RY,
                vec![q],
                vec![],
                vec![theta_y],
            ));
        }

        let opt_ops = passmanager(circuit, n);

        let mut sv_be = Backend::new(StateVector::new_zero(n));
        execute(opt_ops.clone(), &mut sv_be);

        let mut dm_be = Backend::new(DensityMatrix::new_zero(n));
        execute(opt_ops, &mut dm_be);

        let fid = dm_sv_fidelity(dm_be.get_state(), sv_be.get_state());
        assert!(
            (fid - 1.0).abs() < 1e-10,
            "4Q HEA DM vs SV fidelity was {}",
            fid
        );
    }
}
