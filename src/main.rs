use std::io::{self, Write};
use std::process::Command;
use std::path::Path;

use qurasp::circuit::circuit::{circuit_builder, circuit_from_json_interactive};
use qurasp::circuit::quantum_circuit::QuantumCircuit;

fn main() {
    let args: Vec<String> = std::env::args().collect();

    if args.len() > 1 {
        let first_arg = &args[1];
        if first_arg == "--help" || first_arg == "-h" {
            println!("QuRASP: Quantum Rust Accelerated Simulation Platform (v1.0)");
            println!("Usage:");
            println!("  cargo run                              (Launch interactive menu)");
            println!("  cargo run -- <circuit.rs>              (Compile and execute a Rust quantum script)");
            println!("  cargo run -- <circuit.json> [flags]    (Load and execute JSON circuit)");
            println!("  cargo run -- --rust <circuit.rs>       (Compile and execute a Rust quantum script)");
            println!("  cargo run -- --json <circuit.json>     (Load and execute JSON circuit)");
            println!("  cargo run -- --json-str '<json>'       (Execute JSON string directly)");
            println!("  cargo run --example <name>             (Run pre-built examples from examples/ directory)");
            println!();
            println!("Available flags when executing a JSON circuit:");
            println!("  --out <sim|dm|ascii|qasm3|qasm2|ir>    Output format (default: sim)");
            println!("  --shots <N>                            Measurement shots for SV (default: 1024)");
            println!("  --trace <Q>                            Partial trace qubit index for DM");
            println!("  --noise <type:param>                   Apply uniform noise (depolarizing:0.01, amplitude_damping:0.02, bit_flip:0.01, readout:0.03)");
            println!("  --noise-model <path.json>              Load full custom Kraus noise model from JSON file");
            println!("  --json                                 Output results formatted as JSON");
            println!("  --no-opt                               Disable circuit optimization passes");
            println!("  --bloch <file.svg>                     Print each qubit's Bloch vector and save the spheres as an SVG");
            println!("  --seed <N>                             Seed for measurement sampling and noise (reproducible runs)");
            return;
        }

        if first_arg.ends_with(".rs") || (first_arg == "--rust" && args.len() > 2) {
            let rs_path_str = if first_arg == "--rust" { &args[2] } else { first_arg };
            let path = Path::new(rs_path_str);
            if !path.exists() {
                eprintln!("Error: Rust source file '{}' does not exist.", rs_path_str);
                std::process::exit(1);
            }

            std::process::exit(run_rust_script(path));
        }

        if first_arg == "--json" && args.len() > 2 {
            let path = &args[2];
            match QuantumCircuit::from_json_file(path) {
                Ok(qc) => {
                    qc.run_cli();
                    return;
                }
                Err(e) => {
                    eprintln!("Error loading JSON circuit from '{}': {}", path, e);
                    std::process::exit(1);
                }
            }
        }

        if first_arg == "--json-str" && args.len() > 2 {
            let json_content = &args[2];
            match QuantumCircuit::from_json(json_content) {
                Ok(qc) => {
                    qc.run_cli();
                    return;
                }
                Err(e) => {
                    eprintln!("Error parsing JSON circuit string: {}", e);
                    std::process::exit(1);
                }
            }
        }

        if first_arg.ends_with(".json") || (Path::new(first_arg).exists() && !first_arg.ends_with(".rs")) {
            match QuantumCircuit::from_json_file(first_arg) {
                Ok(qc) => {
                    qc.run_cli();
                    return;
                }
                Err(e) => {
                    eprintln!("Error loading JSON circuit from '{}': {}", first_arg, e);
                    std::process::exit(1);
                }
            }
        } else if first_arg.starts_with('{') {
            match QuantumCircuit::from_json(first_arg) {
                Ok(qc) => {
                    qc.run_cli();
                    return;
                }
                Err(e) => {
                    eprintln!("Error parsing JSON circuit: {}", e);
                    std::process::exit(1);
                }
            }
        }
    }

    println!("QuRASP: Quantum Rust Advanced Simulation Platform (v1.0)");
    println!("Choose any one of the following options:");
    println!();
    println!("1. To build an arbitrary circuit");
    println!("2. To run a Rust implementation");
    println!("3. To load and execute a circuit from JSON");
    println!();

    print!("Enter your choice: ");
    io::stdout().flush().unwrap();

    let mut input = String::new();
    io::stdin().read_line(&mut input).unwrap();

    let option: usize = match input.trim().parse() {
        Ok(v) => v,
        Err(_) => {
            println!("Invalid choice.");
            return;
        }
    };

    match option {
        1 => {
            circuit_builder();
        }

        2 => {
            run_rust_file();
        }

        3 => {
            circuit_from_json_interactive();
        }

        _ => {
            println!("Invalid choice. Please enter 1, 2, or 3.");
        }
    }
}

fn run_rust_file() {
    print!("Enter Rust file name: ");
    io::stdout().flush().unwrap();

    let mut filename = String::new();
    io::stdin().read_line(&mut filename).unwrap();

    let filename = filename.trim();

    if filename.is_empty() {
        println!("No file name entered.");
        return;
    }

    let filename = if filename.ends_with(".rs") {
        filename.to_string()
    } else {
        format!("{}.rs", filename)
    };

    let project_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let source_path = if Path::new(&filename).is_absolute() || Path::new(&filename).exists() {
        Path::new(&filename).to_path_buf()
    } else {
        project_root.join(&filename)
    };

    if !source_path.exists() {
        println!("ERROR: File '{}' does not exist.", filename);
        println!("Expected location: {}", source_path.display());
        return;
    }

    println!();
    let code = run_rust_script(&source_path);
    if code == 0 {
        println!("\n[+] Execution completed successfully.");
    } else {
        eprintln!("\n[!] Execution finished with exit code: {}", code);
    }
}

fn run_rust_script(source: &Path) -> i32 {
    let project_root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let examples_dir = project_root.join("examples");
    if let Err(e) = std::fs::create_dir_all(&examples_dir) {
        eprintln!("Cannot create {}: {}", examples_dir.display(), e);
        return 1;
    }
    let stem = source.file_stem().unwrap_or_default().to_string_lossy().to_string();
    let in_examples = source.canonicalize().ok() == examples_dir.join(format!("{stem}.rs")).canonicalize().ok();
    let (name, temp) = if in_examples {
        (stem, None)
    } else {
        let safe: String = stem.chars().map(|c| if c.is_ascii_alphanumeric() { c } else { '_' }).collect();
        let name = format!("qurasp_user_{}_{}", safe, std::process::id());
        let path = examples_dir.join(format!("{name}.rs"));
        if let Err(e) = std::fs::copy(source, &path) {
            eprintln!("Cannot prepare {}: {}", path.display(), e);
            return 1;
        }
        (name, Some(path))
    };
    println!("[+] Running QuRASP Rust circuit script '{}' (release build)...", source.display());
    let status = Command::new("cargo")
        .args(["run", "--release", "--quiet", "--example", &name])
        .current_dir(project_root)
        .status();
    if let Some(path) = temp {
        let _ = std::fs::remove_file(path);
    }
    match status {
        Ok(s) => s.code().unwrap_or(1),
        Err(e) => {
            eprintln!("Could not run cargo: {}", e);
            1
        }
    }
}
