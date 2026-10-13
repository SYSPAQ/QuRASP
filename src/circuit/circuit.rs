use crate::backends::ascii::emit_ascii;
use crate::ir::hir::*;
use crate::noise::noise_model::NoiseModel;
use std::io::{self, Write};

pub fn read_u32(prompt: &str) -> usize {
    print!("{}", prompt);
    io::stdout().flush().unwrap();
    let mut input = String::new();
    io::stdin()
        .read_line(&mut input)
        .expect("Failed to read input");
    input.trim().parse().expect("Invalid number")
}

pub fn read_f64(prompt: &str) -> f64 {
    print!("{}", prompt);
    io::stdout().flush().unwrap();
    let mut input = String::new();
    io::stdin()
        .read_line(&mut input)
        .expect("Failed to read input");
    input.trim().parse().expect("Invalid number")
}

pub fn circuit_builder() {
    println!("=== Interactive Quantum Circuit Builder ===");
    println!();

    print!("Enter number of qubits: ");
    io::stdout().flush().unwrap();
    let mut input = String::new();
    io::stdin().read_line(&mut input).expect("Failed to read");
    let n: usize = input.trim().parse().unwrap_or(2);
    input.clear();

    let mut circuit: Vec<HirOp> = Vec::new();
    println!(
        "\nAdd gates to the circuit (available: H, X, Y, Z, S, T, CX, CCX, CZ, SWAP, CSWAP, RX, RY, RZ)."
    );
    println!("Enter 'D' or 'DONE' to finish adding gates.\n");

    loop {
        input.clear();
        print!("Enter gate (or D to finish): ");
        io::stdout().flush().unwrap();
        io::stdin().read_line(&mut input).unwrap();

        let input_str = input.trim();
        if input_str.eq_ignore_ascii_case("D")
            || input_str.eq_ignore_ascii_case("DONE")
            || input_str.eq_ignore_ascii_case("B")
            || input_str.eq_ignore_ascii_case("QUIT")
        {
            break;
        }

        let gate = match GateKind::from_token(input_str) {
            Some(g) => g,
            None => {
                println!("Unknown gate: '{}'. Please try again.", input_str);
                continue;
            }
        };

        match gate {
            GateKind::H | GateKind::X | GateKind::Y | GateKind::Z | GateKind::S | GateKind::T => {
                let target = vec![read_u32("Enter target qubit: ")];
                if target[0] >= n {
                    println!("Error: Target qubit {} exceeds num_qubits {}", target[0], n);
                    continue;
                }
                circuit.push(HirCircuit::hir_rep(gate, target, vec![], vec![]));
            }
            GateKind::CZ => {
                let control = vec![read_u32("Enter control qubit: ")];
                let target = vec![read_u32("Enter target qubit: ")];
                if control[0] >= n || target[0] >= n || control[0] == target[0] {
                    println!("Error: Invalid control/target indices.");
                    continue;
                }
                circuit.push(HirCircuit::hir_rep(gate, target, control, vec![]));
            }
            GateKind::CX => {
                let num_controls = read_u32("Enter number of control qubits: ");
                let mut control: Vec<usize> = Vec::new();

                for i in 0..num_controls {
                    let q = read_u32(&format!("Enter control qubit {}: ", i + 1));
                    control.push(q);
                }

                let target = vec![read_u32("Enter target qubit: ")];

                if target[0] >= n {
                    println!("Error: Invalid target qubit index.");
                    continue;
                }

                if control.iter().any(|&q| q >= n) {
                    println!("Error: Invalid control qubit index.");
                    continue;
                }

                if control.contains(&target[0]) {
                    println!("Error: Target qubit cannot also be a control qubit.");
                    continue;
                }

                let mut unique_controls = control.clone();
                unique_controls.sort_unstable();
                unique_controls.dedup();

                if unique_controls.len() != control.len() {
                    println!("Error: Control qubits must be unique.");
                    continue;
                }

                circuit.push(HirCircuit::hir_rep(gate, target, control, vec![]));
            }
            GateKind::SWAP => {
                let t0 = read_u32("Enter target qubit 1: ");
                let t1 = read_u32("Enter target qubit 2: ");
                if t0 >= n || t1 >= n || t0 == t1 {
                    println!("Error: Invalid SWAP qubit indices.");
                    continue;
                }
                circuit.push(HirCircuit::hir_rep(gate, vec![t0, t1], vec![], vec![]));
            }
            GateKind::CSWAP => {
                let control = vec![read_u32("Enter control qubit: ")];
                let t0 = read_u32("Enter target qubit 1: ");
                let t1 = read_u32("Enter target qubit 2: ");
                if control[0] >= n
                    || t0 >= n
                    || t1 >= n
                    || control[0] == t0
                    || control[0] == t1
                    || t0 == t1
                {
                    println!("Error: Invalid CSWAP control/target indices.");
                    continue;
                }
                circuit.push(HirCircuit::hir_rep(gate, vec![t0, t1], control, vec![]));
            }
            GateKind::RX | GateKind::RY | GateKind::RZ => {
                let target = vec![read_u32("Enter target qubit: ")];
                if target[0] >= n {
                    println!("Error: Target qubit {} exceeds num_qubits {}", target[0], n);
                    continue;
                }
                let theta = read_f64("Enter angle theta (radians): ");
                circuit.push(HirCircuit::hir_rep(gate, target, vec![], vec![theta]));
            }
            GateKind::I | GateKind::Unitary1Q | GateKind::Unitary2Q => {}
        }
    }

    let qc = crate::circuit::quantum_circuit::QuantumCircuit {
        num_qubits: n as u32,
        num_cbits: 0,
        ops: circuit,
    };

    println!("\n--- Circuit ASCII Visualization ---");
    qc.draw();

    println!("\nApplying optimization passes...");
    let opt_qc = qc.optimize();
    println!("Optimized circuit size: {} operations.", opt_qc.ops.len());

    println!("\nSelect Simulation Engine:");
    println!("1) Statevector Simulation & Measurement Sampling");
    println!("2) Density Matrix Simulation & Partial Trace");
    print!("Enter choice (default 1): ");
    io::stdout().flush().unwrap();
    input.clear();
    io::stdin().read_line(&mut input).unwrap();
    let sim_option: usize = input.trim().parse().unwrap_or(1);

    // Prompt for noise configuration across all options
    let noise_opt = prompt_noise_model();

    if sim_option == 1 {
        print!("Enter number of measurement shots (default 1024): ");
        io::stdout().flush().unwrap();
        input.clear();
        io::stdin().read_line(&mut input).unwrap();
        let shots: usize = input.trim().parse().unwrap_or(1024);

        let res = if let Some(ref nm) = noise_opt {
            opt_qc.simulate_noisy(nm, shots)
        } else {
            opt_qc.simulate(shots)
        };
        println!("\n{}", res.to_display_string());
    } else {
        print!("Enter qubit to trace out (-1 for full density matrix): ");
        io::stdout().flush().unwrap();
        input.clear();
        io::stdin().read_line(&mut input).unwrap();
        let trace_q: isize = input.trim().parse().unwrap_or(-1);
        let trace_opt = if trace_q >= 0 {
            Some(trace_q as usize)
        } else {
            None
        };

        let res = if let Some(ref nm) = noise_opt {
            opt_qc.simulate_dm_noisy(nm, trace_opt)
        } else {
            opt_qc.simulate_dm(trace_opt)
        };
        println!("\n{}", res.to_display_string());
    }
}

pub fn circuit_from_json_interactive() {
    println!("=== Quantum Circuit JSON Loader & Runner ===");
    println!();
    print!("Enter JSON file path or JSON string: ");
    io::stdout().flush().unwrap();

    let mut input = String::new();
    io::stdin().read_line(&mut input).unwrap();
    let trimmed = input.trim();

    if trimmed.is_empty() {
        println!("No input provided.");
        return;
    }

    let json_content = if std::path::Path::new(trimmed).exists() {
        match std::fs::read_to_string(trimmed) {
            Ok(s) => s,
            Err(e) => {
                println!("Error reading file '{}': {}", trimmed, e);
                return;
            }
        }
    } else {
        trimmed.to_string()
    };

    let qc = match crate::circuit::quantum_circuit::QuantumCircuit::from_json(&json_content) {
        Ok(c) => c,
        Err(e) => {
            println!("\nFailed to parse JSON quantum circuit:");
            println!("{}", e);
            return;
        }
    };

    let n = qc.num_qubits as usize;
    println!(
        "\nSuccessfully loaded circuit with {} qubits and {} gates.",
        n,
        qc.ops.len()
    );

    let ir = qc.to_ir();
    println!("\n--- Circuit ASCII Visualization ---");
    print!("{}", emit_ascii(&ir));

    println!("\nSelect Simulation Engine:");
    println!("1) Statevector Simulation & Measurement Sampling");
    println!("2) Density Matrix Simulation & Partial Trace");
    print!("Enter choice (default 1): ");
    io::stdout().flush().unwrap();
    input.clear();
    io::stdin().read_line(&mut input).unwrap();
    let sim_option: usize = input.trim().parse().unwrap_or(1);

    let noise_opt = prompt_noise_model();

    if sim_option == 1 {
        print!("Enter number of measurement shots (default 1024): ");
        io::stdout().flush().unwrap();
        input.clear();
        io::stdin().read_line(&mut input).unwrap();
        let shots: usize = input.trim().parse().unwrap_or(1024);

        let res = if let Some(ref nm) = noise_opt {
            qc.simulate_noisy(nm, shots)
        } else {
            qc.simulate(shots)
        };
        println!("\n{}", res.to_display_string());
    } else {
        print!("Enter qubit to trace out (-1 for full density matrix): ");
        io::stdout().flush().unwrap();
        input.clear();
        io::stdin().read_line(&mut input).unwrap();
        let trace_q: isize = input.trim().parse().unwrap_or(-1);
        let trace_opt = if trace_q >= 0 {
            Some(trace_q as usize)
        } else {
            None
        };

        let res = if let Some(ref nm) = noise_opt {
            qc.simulate_dm_noisy(nm, trace_opt)
        } else {
            qc.simulate_dm(trace_opt)
        };
        println!("\n{}", res.to_display_string());
    }
}

pub fn prompt_noise_model() -> Option<NoiseModel> {
    println!("\nSelect Noise Configuration:");
    println!("1) Ideal (Noiseless)");
    println!("2) Single-Qubit & Two-Qubit Depolarizing Noise");
    println!("3) Amplitude Damping (T1 Relaxation)");
    println!("4) Phase Damping (T2 Pure Dephasing)");
    println!("5) Bit-Flip Noise");
    println!("6) Phase-Flip Noise");
    println!("7) Measurement Readout Error Only");
    println!("8) Load Custom Noise Model from JSON File");
    print!("Enter choice (default 1): ");
    io::stdout().flush().unwrap();
    let mut input = String::new();
    io::stdin().read_line(&mut input).unwrap();
    let choice: usize = input.trim().parse().unwrap_or(1);

    match choice {
        2 => {
            print!("Enter 1-qubit depolarizing error rate p (e.g. 0.01): ");
            io::stdout().flush().unwrap();
            input.clear();
            io::stdin().read_line(&mut input).unwrap();
            let p: f64 = input.trim().parse().unwrap_or(0.01);
            let mut nm = NoiseModel::new();
            nm.add_all_qubit_depolarizing(p);
            nm.add_all_qubit_depolarizing_2q(p * 2.0);
            Some(nm)
        }
        3 => {
            print!("Enter amplitude damping parameter gamma (e.g. 0.02): ");
            io::stdout().flush().unwrap();
            input.clear();
            io::stdin().read_line(&mut input).unwrap();
            let gamma: f64 = input.trim().parse().unwrap_or(0.02);
            let mut nm = NoiseModel::new();
            nm.add_all_qubit_amplitude_damping(gamma);
            Some(nm)
        }
        4 => {
            print!("Enter phase damping parameter lambda (e.g. 0.02): ");
            io::stdout().flush().unwrap();
            input.clear();
            io::stdin().read_line(&mut input).unwrap();
            let lambda: f64 = input.trim().parse().unwrap_or(0.02);
            let mut nm = NoiseModel::new();
            nm.add_all_qubit_phase_damping(lambda);
            Some(nm)
        }
        5 => {
            print!("Enter bit-flip error probability p (e.g. 0.01): ");
            io::stdout().flush().unwrap();
            input.clear();
            io::stdin().read_line(&mut input).unwrap();
            let p: f64 = input.trim().parse().unwrap_or(0.01);
            let mut nm = NoiseModel::new();
            nm.add_all_qubit_bit_flip(p);
            Some(nm)
        }
        6 => {
            print!("Enter phase-flip error probability p (e.g. 0.01): ");
            io::stdout().flush().unwrap();
            input.clear();
            io::stdin().read_line(&mut input).unwrap();
            let p: f64 = input.trim().parse().unwrap_or(0.01);
            let mut nm = NoiseModel::new();
            nm.add_all_qubit_phase_flip(p);
            Some(nm)
        }
        7 => {
            print!("Enter measurement readout error rate (e.g. 0.03): ");
            io::stdout().flush().unwrap();
            input.clear();
            io::stdin().read_line(&mut input).unwrap();
            let p: f64 = input.trim().parse().unwrap_or(0.03);
            let mut nm = NoiseModel::new();
            nm.add_readout_error(p, p);
            Some(nm)
        }
        8 => {
            print!("Enter JSON noise model file path: ");
            io::stdout().flush().unwrap();
            input.clear();
            io::stdin().read_line(&mut input).unwrap();
            let path = input.trim();
            match NoiseModel::from_json_file(path) {
                Ok(nm) => Some(nm),
                Err(e) => {
                    println!("Failed to load noise model: {}. Running noiseless.", e);
                    None
                }
            }
        }
        _ => None,
    }
}
