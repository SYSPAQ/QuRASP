use std::env;
use std::f64::consts::PI;
use std::time::Instant;

use num_complex::Complex;
use rayon::ThreadPoolBuilder;
use serde::Serialize;

use qurasp::backend::backend::Backend;
use qurasp::backend::quantum_backend::QuantumBackend;
use qurasp::circuit::quantum_circuit::QuantumCircuit;
use qurasp::density_matrix::density_matrix::DensityMatrix;
use qurasp::execution::execution::execute;
use qurasp::ir::hir::{GateKind, HirCircuit, HirOp};
use qurasp::noise::noise_model::NoiseModel;
use qurasp::pass_manager::passmanager::{
    pass_rotation_fusion, pass_self_inverse, pass_zero_angle_pruning, passmanager,
};
use qurasp::state_vector::statevector::StateVector;

#[derive(Serialize, Clone, Debug)]
pub struct BenchmarkResult {
    pub simulator: String,
    pub representation: String,
    pub benchmark: String,
    pub num_qubits: usize,
    pub num_threads: usize,
    pub num_gates: usize,
    pub depth: usize,
    pub repeats: usize,
    pub mean_time_ms: f64,
    pub std_dev_ms: f64,
    pub min_time_ms: f64,
    pub max_time_ms: f64,
    pub throughput_mops: f64,
    pub effective_bandwidth_gbps: f64,
    pub memory_mb: f64,
    pub peak_rss_mb: f64,
    pub total_probability: f64,
    #[serde(default)]
    pub noise_model: String,
    #[serde(default)]
    pub noise_rate: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub state_sample: Option<Vec<(f64, f64)>>, // (real, imag) pairs
}

#[cfg(target_os = "windows")]
fn get_peak_rss_mb() -> f64 {
    use std::mem::MaybeUninit;
    #[repr(C)]
    #[allow(non_snake_case)]
    struct PROCESS_MEMORY_COUNTERS {
        cb: u32,
        PageFaultCount: u32,
        PeakWorkingSetSize: usize,
        WorkingSetSize: usize,
        QuotaPeakPagedPoolUsage: usize,
        QuotaPagedPoolUsage: usize,
        QuotaPeakNonPagedPoolUsage: usize,
        QuotaNonPagedPoolUsage: usize,
        PagefileUsage: usize,
        PeakPagefileUsage: usize,
    }
    #[link(name = "psapi")]
    unsafe extern "system" {
        fn GetCurrentProcess() -> *mut std::ffi::c_void;
        fn GetProcessMemoryInfo(
            hProcess: *mut std::ffi::c_void,
            ppmc: *mut PROCESS_MEMORY_COUNTERS,
            cb: u32,
        ) -> i32;
    }
    unsafe {
        let mut pmc = MaybeUninit::<PROCESS_MEMORY_COUNTERS>::uninit();
        let handle = GetCurrentProcess();
        if GetProcessMemoryInfo(
            handle,
            pmc.as_mut_ptr(),
            std::mem::size_of::<PROCESS_MEMORY_COUNTERS>() as u32,
        ) != 0
        {
            let pmc = pmc.assume_init();
            return pmc.PeakWorkingSetSize as f64 / (1024.0 * 1024.0);
        }
    }
    0.0
}

#[cfg(not(target_os = "windows"))]
fn get_peak_rss_mb() -> f64 {
    if let Ok(status) = std::fs::read_to_string("/proc/self/status") {
        for line in status.lines() {
            if line.starts_with("VmPeak:") || line.starts_with("VmHWM:") {
                let parts: Vec<&str> = line.split_whitespace().collect();
                if parts.len() >= 2 {
                    if let Ok(kb) = parts[1].parse::<f64>() {
                        return kb / 1024.0;
                    }
                }
            }
        }
    }
    0.0
}

/// Builds a test circuit with redundant/fusible gates to evaluate the compiler pass-manager
pub fn build_unoptimized_circuit(n: usize, depth: usize, seed: u64) -> Vec<HirOp> {
    let mut circuit = Vec::new();
    let mut rng = PortableRng::new(seed);
    for _ in 0..depth {
        for q in 0..n {
            let theta1 = rng.next_f64() * PI;
            let theta2 = rng.next_f64() * PI;
            // Fusible RZ rotations
            circuit.push(HirCircuit::hir_rep(
                GateKind::RZ,
                vec![q],
                vec![],
                vec![theta1],
            ));
            circuit.push(HirCircuit::hir_rep(
                GateKind::RZ,
                vec![q],
                vec![],
                vec![theta2],
            ));
            // Self-inverse cancelling Hadamards
            circuit.push(HirCircuit::hir_rep(GateKind::H, vec![q], vec![], vec![]));
            circuit.push(HirCircuit::hir_rep(GateKind::H, vec![q], vec![], vec![]));
            // Self-inverse cancelling Pauli X
            circuit.push(HirCircuit::hir_rep(GateKind::X, vec![q], vec![], vec![]));
            circuit.push(HirCircuit::hir_rep(GateKind::X, vec![q], vec![], vec![]));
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
    circuit
}

pub struct PortableRng {
    pub state: u64,
}

impl PortableRng {
    pub fn new(seed: u64) -> Self {
        PortableRng { state: seed }
    }
    pub fn next_u64(&mut self) -> u64 {
        self.state = self
            .state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.state
    }
    pub fn next_f64(&mut self) -> f64 {
        let v = (self.next_u64() >> 11) as f64;
        v / ((1_u64 << 53) as f64)
    }
    pub fn next_range(&mut self, max: usize) -> usize {
        (self.next_u64() as usize) % max
    }
}

/// Builds an exact canonical Quantum Fourier Transform (QFT) circuit
pub fn build_qft_circuit(n: usize) -> Vec<HirOp> {
    let mut circuit = Vec::new();

    for i in 0..n {
        circuit.push(HirCircuit::hir_rep(GateKind::H, vec![i], vec![], vec![]));

        for j in (i + 1)..n {
            let k = (j - i) + 1;
            let theta = 2.0 * PI / (1_u64 << k) as f64;

            // Controlled-Phase(theta) decomposed into RZ and CX:
            // RZ(i, theta/2), RZ(j, theta/2), CX(target=j, control=i), RZ(j, -theta/2), CX(target=j, control=i)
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

    // SWAP network to reverse qubit order
    let mut i = 0;
    let mut j = if n > 0 { n - 1 } else { 0 };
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

    circuit
}

/// Builds a deterministic Random Quantum Circuit (RQC)
pub fn build_rqc_circuit(n: usize, depth: usize, seed: u64) -> Vec<HirOp> {
    let mut circuit = Vec::new();
    let mut rng = PortableRng::new(seed);

    let gate_choices = [
        GateKind::H,
        GateKind::RX,
        GateKind::RY,
        GateKind::RZ,
        GateKind::T,
    ];

    for d in 0..depth {
        // Single-qubit rotation layer
        for q in 0..n {
            let g = gate_choices[rng.next_range(gate_choices.len())];
            match g {
                GateKind::RX | GateKind::RY | GateKind::RZ => {
                    let theta = rng.next_f64() * 2.0 * PI;
                    circuit.push(HirCircuit::hir_rep(g, vec![q], vec![], vec![theta]));
                }
                _ => {
                    circuit.push(HirCircuit::hir_rep(g, vec![q], vec![], vec![]));
                }
            }
        }

        // 2-qubit entangling layer (alternating even/odd CX pairs)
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

    circuit
}

/// Builds a Hardware-Efficient Ansatz (HEA / VQE) circuit for quantum chemistry / optimization
pub fn build_hea_circuit(n: usize, depth: usize, seed: u64) -> Vec<HirOp> {
    let mut circuit = Vec::new();
    let mut rng = PortableRng::new(seed);

    for _d in 0..depth {
        // Single-qubit Ry-Rz rotation layer
        for q in 0..n {
            let theta_y = rng.next_f64() * 2.0 * PI;
            let theta_z = rng.next_f64() * 2.0 * PI;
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

        // Entangling linear CX chain
        for q in 0..(n - 1) {
            circuit.push(HirCircuit::hir_rep(
                GateKind::CX,
                vec![q + 1],
                vec![q],
                vec![],
            ));
        }
    }

    // Final rotation layer
    for q in 0..n {
        let theta_y = rng.next_f64() * 2.0 * PI;
        circuit.push(HirCircuit::hir_rep(
            GateKind::RY,
            vec![q],
            vec![],
            vec![theta_y],
        ));
    }

    circuit
}

/// Builds a GHZ (Greenberger–Horne–Zeilinger) state preparation circuit
pub fn build_ghz_circuit(n: usize) -> Vec<HirOp> {
    let mut circuit = Vec::new();
    if n == 0 {
        return circuit;
    }

    circuit.push(HirCircuit::hir_rep(GateKind::H, vec![0], vec![], vec![]));

    for q in 0..(n - 1) {
        circuit.push(HirCircuit::hir_rep(
            GateKind::CX,
            vec![q + 1],
            vec![q],
            vec![],
        ));
    }

    circuit
}

/// Builds a high-density microbenchmark circuit for throughput testing
pub fn build_micro_circuit(n: usize, num_gates: usize, two_qubit: bool) -> Vec<HirOp> {
    let mut circuit = Vec::with_capacity(num_gates);

    if two_qubit && n >= 2 {
        for g in 0..num_gates {
            let c = g % (n - 1);
            let t = c + 1;
            circuit.push(HirCircuit::hir_rep(GateKind::CX, vec![t], vec![c], vec![]));
        }
    } else {
        for g in 0..num_gates {
            let q = g % n;
            if g % 2 == 0 {
                circuit.push(HirCircuit::hir_rep(GateKind::H, vec![q], vec![], vec![]));
            } else {
                circuit.push(HirCircuit::hir_rep(
                    GateKind::RZ,
                    vec![q],
                    vec![],
                    vec![PI / 4.0],
                ));
            }
        }
    }

    circuit
}

pub fn execute_circuit_dm_noisy(
    circuit: &[HirOp],
    backend: &mut Backend<DensityMatrix>,
    noise: &NoiseModel,
) {
    for op in circuit {
        match op {
            HirOp::Gate(g) => {
                backend.execute_gate(g);
                if g.targets.len() == 1 && g.controls.is_empty() {
                    let target = g.targets[0];
                    if let Some(ch) = noise.get_1q_noise(g.kind, target) {
                        backend.get_state_mut().apply_noise_1q(target, ch);
                    }
                } else if g.kind == GateKind::CX || g.kind == GateKind::CZ {
                    let q0 = g.controls[0];
                    let q1 = g.targets[0];
                    if let Some(ch) = noise.get_2q_noise(g.kind, q0, q1) {
                        backend.get_state_mut().apply_noise_2q(q0, q1, ch);
                    }
                } else if g.targets.len() == 2 && g.controls.is_empty() {
                    let q0 = g.targets[0];
                    let q1 = g.targets[1];
                    if let Some(ch) = noise.get_2q_noise(g.kind, q0, q1) {
                        backend.get_state_mut().apply_noise_2q(q0, q1, ch);
                    }
                } else if g.controls.len() == 1 && g.targets.len() == 1 {
                    let q0 = g.controls[0];
                    let q1 = g.targets[0];
                    if let Some(ch) = noise.get_2q_noise(g.kind, q0, q1) {
                        backend.get_state_mut().apply_noise_2q(q0, q1, ch);
                    }
                }
            }
            HirOp::Measure(_) => {}
        }
    }
}

fn run_single_benchmark_sv(
    name: &str,
    n: usize,
    num_threads: usize,
    circuit: &[HirOp],
    repeats: usize,
    warmup: usize,
    export_state: bool,
    depth: usize,
    noise: Option<&NoiseModel>,
    noise_label: &str,
    noise_rate: f64,
) -> BenchmarkResult {
    let size = 1usize << n;
    let bytes_per_amp = std::mem::size_of::<Complex<f64>>(); // 16 bytes
    let memory_mb = (size * bytes_per_amp) as f64 / (1024.0 * 1024.0);

    let opt_circuit = passmanager(circuit.to_vec(), n);

    let pool = ThreadPoolBuilder::new()
        .num_threads(num_threads)
        .build()
        .expect("Failed to build Rayon thread pool");

    pool.install(|| {
        // Warm-up runs
        for _ in 0..warmup {
            let sv = StateVector::new_zero(n);
            let mut backend = Backend::new(sv);
            execute(opt_circuit.clone(), &mut backend);
        }

        let mut times = Vec::with_capacity(repeats);
        let mut last_prob = 1.0;
        let mut state_sample = None;

        for r in 0..repeats {
            let sv = StateVector::new_zero(n);
            let mut backend = Backend::new(sv);

            let start = Instant::now();
            execute(opt_circuit.clone(), &mut backend);
            let elapsed = start.elapsed().as_secs_f64() * 1000.0; // ms
            times.push(elapsed);

            if r == repeats - 1 {
                backend.get_state_mut().canonicalize();
                let amps = &backend.get_state().amplitude;
                let total_prob: f64 = amps.iter().map(|c| c.norm_sqr()).sum();
                last_prob = total_prob;

                if export_state {
                    let sample_len = size.min(1024);
                    let sample: Vec<(f64, f64)> =
                        amps[0..sample_len].iter().map(|c| (c.re, c.im)).collect();
                    state_sample = Some(sample);
                }
            }
        }

        let mean_time: f64 = times.iter().sum::<f64>() / (times.len() as f64);
        let min_time = times.iter().cloned().fold(f64::INFINITY, f64::min);
        let max_time = times.iter().cloned().fold(f64::NEG_INFINITY, f64::max);

        let variance = if times.len() > 1 {
            times.iter().map(|t| (t - mean_time).powi(2)).sum::<f64>() / ((times.len() - 1) as f64)
        } else {
            0.0
        };
        let std_dev = variance.sqrt();

        let num_gates = circuit.len();
        let throughput = if mean_time > 0.0 {
            (num_gates as f64 / (mean_time / 1000.0)) / 1_000_000.0
        } else {
            0.0
        };

        // Effective Memory Bandwidth = (Gates * StateVector_Size * 16 bytes) / (Time_in_sec * 10^9)
        let total_bytes_streamed = num_gates as f64 * (size as f64 * 16.0);
        let effective_bandwidth = if mean_time > 0.0 {
            (total_bytes_streamed / (mean_time / 1000.0)) / 1e9
        } else {
            0.0
        };

        let sim_name = if noise.is_some() {
            "QSRust (Noisy SV)".to_string()
        } else {
            "QSRust".to_string()
        };

        BenchmarkResult {
            simulator: sim_name,
            representation: "statevector".to_string(),
            benchmark: name.to_string(),
            num_qubits: n,
            num_threads,
            num_gates,
            depth,
            repeats,
            mean_time_ms: mean_time,
            std_dev_ms: std_dev,
            min_time_ms: min_time,
            max_time_ms: max_time,
            throughput_mops: throughput,
            effective_bandwidth_gbps: effective_bandwidth,
            memory_mb,
            peak_rss_mb: get_peak_rss_mb(),
            total_probability: last_prob,
            noise_model: noise_label.to_string(),
            noise_rate,
            state_sample,
        }
    })
}

fn run_single_benchmark_dm(
    name: &str,
    n: usize,
    num_threads: usize,
    circuit: &[HirOp],
    repeats: usize,
    warmup: usize,
    export_state: bool,
    depth: usize,
    noise: Option<&NoiseModel>,
    noise_label: &str,
    noise_rate: f64,
) -> BenchmarkResult {
    let dim = 1usize << n;
    let dmsize = dim * dim;
    let bytes_per_amp = std::mem::size_of::<Complex<f64>>(); // 16 bytes
    let memory_mb = (dmsize * bytes_per_amp) as f64 / (1024.0 * 1024.0);

    let opt_circuit = passmanager(circuit.to_vec(), n);

    let pool = ThreadPoolBuilder::new()
        .num_threads(num_threads)
        .build()
        .expect("Failed to build Rayon thread pool");

    pool.install(|| {
        // Warm-up runs
        for _ in 0..warmup {
            let dm = DensityMatrix::new_zero(n);
            let mut backend = Backend::new(dm);
            if let Some(nm) = noise {
                execute_circuit_dm_noisy(&opt_circuit, &mut backend, nm);
            } else {
                execute(opt_circuit.clone(), &mut backend);
            }
        }

        let mut times = Vec::with_capacity(repeats);
        let mut last_prob = 1.0;
        let mut state_sample = None;

        for r in 0..repeats {
            let dm = DensityMatrix::new_zero(n);
            let mut backend = Backend::new(dm);

            let start = Instant::now();
            if let Some(nm) = noise {
                execute_circuit_dm_noisy(&opt_circuit, &mut backend, nm);
            } else {
                execute(opt_circuit.clone(), &mut backend);
            }
            let elapsed = start.elapsed().as_secs_f64() * 1000.0; // ms
            times.push(elapsed);

            if r == repeats - 1 {
                let data = &backend.get_state().data;
                let total_prob: f64 = (0..dim).map(|i| data[i * dim + i].re).sum();
                last_prob = total_prob;

                if export_state {
                    let sample_len = dmsize.min(1024);
                    let sample: Vec<(f64, f64)> =
                        data[0..sample_len].iter().map(|c| (c.re, c.im)).collect();
                    state_sample = Some(sample);
                }
            }
        }

        let mean_time: f64 = times.iter().sum::<f64>() / (times.len() as f64);
        let min_time = times.iter().cloned().fold(f64::INFINITY, f64::min);
        let max_time = times.iter().cloned().fold(f64::NEG_INFINITY, f64::max);

        let variance = if times.len() > 1 {
            times.iter().map(|t| (t - mean_time).powi(2)).sum::<f64>() / ((times.len() - 1) as f64)
        } else {
            0.0
        };
        let std_dev = variance.sqrt();

        let num_gates = circuit.len();
        let throughput = if mean_time > 0.0 {
            (num_gates as f64 / (mean_time / 1000.0)) / 1_000_000.0
        } else {
            0.0
        };

        // Effective Memory Bandwidth = (Gates * DensityMatrix_Size * 16 bytes) / (Time_in_sec * 10^9)
        let total_bytes_streamed = num_gates as f64 * (dmsize as f64 * 16.0);
        let effective_bandwidth = if mean_time > 0.0 {
            (total_bytes_streamed / (mean_time / 1000.0)) / 1e9
        } else {
            0.0
        };

        let sim_name = if noise.is_some() {
            "QSRust (DensityMatrix Noisy)".to_string()
        } else {
            "QSRust (DensityMatrix)".to_string()
        };

        BenchmarkResult {
            simulator: sim_name,
            representation: "density_matrix".to_string(),
            benchmark: name.to_string(),
            num_qubits: n,
            num_threads,
            num_gates,
            depth,
            repeats,
            mean_time_ms: mean_time,
            std_dev_ms: std_dev,
            min_time_ms: min_time,
            max_time_ms: max_time,
            throughput_mops: throughput,
            effective_bandwidth_gbps: effective_bandwidth,
            memory_mb,
            peak_rss_mb: get_peak_rss_mb(),
            total_probability: last_prob,
            noise_model: noise_label.to_string(),
            noise_rate,
            state_sample,
        }
    })
}

fn print_usage() {
    eprintln!("Usage: qsrust_benchmark [options]");
    eprintln!("Options:");
    eprintln!(
        "  --representation, -r <statevector|density_matrix>  Representation mode (default: statevector)"
    );
    eprintln!(
        "  --circuit <qft|rqc|hea|ghz|micro1q|micro2q|all|file.json> Circuit type or JSON file (default: all)"
    );
    eprintln!(
        "  --input-circuit, --json-circuit <path|json>       Load custom circuit from JSON file or string"
    );
    eprintln!(
        "  --qubits <N[,N2,...]>                              Qubit counts (defaults: SV: 10..24, DM: 2..12)"
    );
    eprintln!(
        "  --threads <T[,T2,...]>                             Thread counts (default: all cores)"
    );
    eprintln!(
        "  --depth <D>                                        Depth for RQC/HEA (default: 10)"
    );
    eprintln!(
        "  --repeats <R>                                      Number of benchmark iterations (default: 5)"
    );
    eprintln!(
        "  --warmup <W>                                       Number of warmup iterations (default: 1)"
    );
    eprintln!(
        "  --micro-gates <G>                                  Gate count for microbenchmarks (default: 200)"
    );
    eprintln!(
        "  --noise <none|depolarizing|damping|dephasing>      Quantum noise channel (default: none)"
    );
    eprintln!(
        "  --noise-rate <P>                                   Quantum error probability / rate (default: 0.001)"
    );
    eprintln!("  --noise-model <path>                               Custom JSON NoiseModel file");
    eprintln!(
        "  --export-state                                     Export state sample for fidelity checks"
    );
    eprintln!("  --json                                             Output results as JSON");
    eprintln!("  --help                                             Print this help message");
}

fn main() {
    let args: Vec<String> = env::args().collect();

    let mut representation = "statevector".to_string();
    let mut circuit_type = "all".to_string();
    let mut custom_circuit_json: Option<String> = None;
    let mut qubit_list: Option<Vec<usize>> = None;
    let mut thread_list = vec![rayon::current_num_threads()];
    let mut depth = 10;
    let mut repeats = 5;
    let mut warmup = 1;
    let mut micro_gates = 200;
    let mut export_state = false;
    let mut json_output = false;
    let mut noise_type = "none".to_string();
    let mut noise_rate = 0.001f64;
    let mut custom_noise_model: Option<NoiseModel> = None;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--representation" | "-r" => {
                i += 1;
                if i < args.len() {
                    let r = args[i].to_lowercase();
                    if r == "dm" || r == "density_matrix" {
                        representation = "density_matrix".to_string();
                    } else {
                        representation = "statevector".to_string();
                    }
                }
            }
            "--circuit" => {
                i += 1;
                if i < args.len() {
                    let val = args[i].clone();
                    if val.ends_with(".json")
                        || std::path::Path::new(&val).exists()
                        || val.starts_with('{')
                    {
                        custom_circuit_json = Some(val);
                        circuit_type = "custom".to_string();
                    } else {
                        circuit_type = val;
                    }
                }
            }
            "--input-circuit" | "--json-circuit" | "--circuit-json" | "--json-input" => {
                i += 1;
                if i < args.len() {
                    custom_circuit_json = Some(args[i].clone());
                    circuit_type = "custom".to_string();
                }
            }
            "--qubits" => {
                i += 1;
                if i < args.len() {
                    qubit_list = Some(
                        args[i]
                            .split(',')
                            .filter_map(|s| s.trim().parse::<usize>().ok())
                            .collect(),
                    );
                }
            }
            "--threads" => {
                i += 1;
                if i < args.len() {
                    thread_list = args[i]
                        .split(',')
                        .filter_map(|s| s.trim().parse::<usize>().ok())
                        .collect();
                }
            }
            "--depth" => {
                i += 1;
                if i < args.len() {
                    depth = args[i].parse().unwrap_or(10);
                }
            }
            "--repeats" => {
                i += 1;
                if i < args.len() {
                    repeats = args[i].parse().unwrap_or(5);
                }
            }
            "--warmup" => {
                i += 1;
                if i < args.len() {
                    warmup = args[i].parse().unwrap_or(1);
                }
            }
            "--micro-gates" => {
                i += 1;
                if i < args.len() {
                    micro_gates = args[i].parse().unwrap_or(200);
                }
            }
            "--noise" => {
                i += 1;
                if i < args.len() {
                    noise_type = args[i].to_lowercase();
                }
            }
            "--noise-rate" | "--error-rate" => {
                i += 1;
                if i < args.len() {
                    noise_rate = args[i].parse().unwrap_or(0.001);
                }
            }
            "--noise-model" => {
                i += 1;
                if i < args.len() {
                    match NoiseModel::from_json_file(&args[i]) {
                        Ok(nm) => {
                            custom_noise_model = Some(nm);
                            noise_type = "custom".to_string();
                        }
                        Err(e) => eprintln!(
                            "Warning: Failed to load noise model file '{}': {}",
                            args[i], e
                        ),
                    }
                }
            }
            "--export-state" => {
                export_state = true;
            }
            "--json" => {
                json_output = true;
            }
            "--help" | "-h" => {
                print_usage();
                return;
            }
            _ => {
                eprintln!("Unknown option: {}", args[i]);
                print_usage();
                return;
            }
        }
        i += 1;
    }

    let active_noise_model: Option<NoiseModel> = if custom_noise_model.is_some() {
        custom_noise_model
    } else if noise_type != "none" && noise_rate > 0.0 {
        let mut nm = NoiseModel::new();
        match noise_type.as_str() {
            "depolarizing" | "depol" => {
                nm.add_all_qubit_depolarizing(noise_rate);
                nm.add_all_qubit_depolarizing_2q(noise_rate * 2.0);
            }
            "damping" | "amplitude_damping" | "ad" => {
                nm.add_all_qubit_amplitude_damping(noise_rate);
            }
            "dephasing" | "phase_damping" | "pd" => {
                nm.add_all_qubit_phase_damping(noise_rate);
            }
            "bit_flip" | "bitflip" => {
                nm.add_all_qubit_bit_flip(noise_rate);
            }
            "phase_flip" | "phaseflip" => {
                nm.add_all_qubit_phase_flip(noise_rate);
            }
            _ => {
                nm.add_all_qubit_depolarizing(noise_rate);
                nm.add_all_qubit_depolarizing_2q(noise_rate * 2.0);
            }
        }
        Some(nm)
    } else {
        None
    };

    let is_dm = representation == "density_matrix";

    let custom_circuit_loaded = if let Some(ref source) = custom_circuit_json {
        let qc = if std::path::Path::new(source).exists() {
            QuantumCircuit::from_json_file(source)
        } else {
            QuantumCircuit::from_json(source)
        };
        match qc {
            Ok(c) => Some(c),
            Err(e) => {
                eprintln!("Error loading custom JSON circuit: {}", e);
                return;
            }
        }
    } else {
        None
    };

    let (benchmarks_to_run, final_qubits): (Vec<String>, Vec<usize>) =
        if let Some(ref qc) = custom_circuit_loaded {
            let nq = qc.num_qubits as usize;
            let q_list = qubit_list.unwrap_or_else(|| vec![nq]);
            (vec!["custom_json".to_string()], q_list)
        } else {
            let q_list = qubit_list.unwrap_or_else(|| {
                if is_dm {
                    vec![2, 4, 6, 8, 10, 12]
                } else {
                    vec![10, 12, 14, 16, 18, 20, 22, 24]
                }
            });
            let b_list: Vec<String> = match circuit_type.as_str() {
                "qft" => vec!["qft".to_string()],
                "rqc" => vec!["rqc".to_string()],
                "hea" | "vqe" => vec!["hea".to_string()],
                "ghz" => vec!["ghz".to_string()],
                "micro1q" => vec!["micro1q".to_string()],
                "micro2q" => vec!["micro2q".to_string()],
                "micro" => vec!["micro1q".to_string(), "micro2q".to_string()],
                "opt_unopt" => vec!["opt_unopt".to_string()],
                "opt_self_inverse" => vec!["opt_self_inverse".to_string()],
                "opt_rotation_fusion" => vec!["opt_rotation_fusion".to_string()],
                "opt_zero_pruning" => vec!["opt_zero_pruning".to_string()],
                "opt_passmanager" => vec!["opt_passmanager".to_string()],
                "opt" | "optimizer" => vec!["opt_unopt".to_string(), "opt_passmanager".to_string()],
                "ablation" => vec![
                    "opt_unopt".to_string(),
                    "opt_self_inverse".to_string(),
                    "opt_rotation_fusion".to_string(),
                    "opt_zero_pruning".to_string(),
                    "opt_passmanager".to_string(),
                ],
                "all" => {
                    if is_dm {
                        vec![
                            "qft".to_string(),
                            "rqc".to_string(),
                            "hea".to_string(),
                            "ghz".to_string(),
                            "micro1q".to_string(),
                            "micro2q".to_string(),
                        ]
                    } else {
                        vec![
                            "qft".to_string(),
                            "rqc".to_string(),
                            "hea".to_string(),
                            "ghz".to_string(),
                            "micro1q".to_string(),
                            "micro2q".to_string(),
                            "opt_unopt".to_string(),
                            "opt_self_inverse".to_string(),
                            "opt_rotation_fusion".to_string(),
                            "opt_zero_pruning".to_string(),
                            "opt_passmanager".to_string(),
                        ]
                    }
                }
                other => {
                    eprintln!("Unknown circuit type: {}", other);
                    return;
                }
            };
            (b_list, q_list)
        };

    let mut results = Vec::new();

    if !json_output {
        let title = format!(
            "QSRust ({}) Quantum Simulator Benchmark Suite",
            representation.to_uppercase()
        );
        println!(
            "=========================================================================================================="
        );
        println!("{:^106}", title);
        println!(
            "=========================================================================================================="
        );
        println!(
            "{:<16} | {:<8} | {:<8} | {:<8} | {:<12} | {:<10} | {:<12} | {:<10} | {:<8}",
            "Benchmark",
            "Qubits",
            "Threads",
            "Gates",
            "Mean (ms)",
            "StdDev",
            "Throughput",
            "Bandwidth",
            "Mem (MB)"
        );
        println!(
            "----------------------------------------------------------------------------------------------------------"
        );
    }

    for bench in &benchmarks_to_run {
        for &num_threads in &thread_list {
            for &n in &final_qubits {
                let (circuit, bench_depth) = match bench.as_str() {
                    "custom_json" => {
                        let qc = custom_circuit_loaded.as_ref().unwrap();
                        (qc.ops.clone(), qc.ops.len())
                    }
                    "qft" => (build_qft_circuit(n), n),
                    "rqc" => (build_rqc_circuit(n, depth, 42), depth),
                    "hea" => (build_hea_circuit(n, depth, 42), depth),
                    "ghz" => (build_ghz_circuit(n), n),
                    "micro1q" => (build_micro_circuit(n, micro_gates, false), micro_gates),
                    "micro2q" => (build_micro_circuit(n, micro_gates, true), micro_gates),
                    "opt_unopt" => (build_unoptimized_circuit(n, depth, 42), depth),
                    "opt_self_inverse" => {
                        let unopt = build_unoptimized_circuit(n, depth, 42);
                        (pass_self_inverse(unopt), depth)
                    }
                    "opt_rotation_fusion" => {
                        let unopt = build_unoptimized_circuit(n, depth, 42);
                        (pass_rotation_fusion(unopt), depth)
                    }
                    "opt_zero_pruning" => {
                        let unopt = build_unoptimized_circuit(n, depth, 42);
                        (pass_zero_angle_pruning(unopt), depth)
                    }
                    "opt_passmanager" => {
                        let unopt = build_unoptimized_circuit(n, depth, 42);
                        (passmanager(unopt, n), depth)
                    }
                    _ => continue,
                };

                let res = if is_dm {
                    run_single_benchmark_dm(
                        bench,
                        n,
                        num_threads,
                        &circuit,
                        repeats,
                        warmup,
                        export_state,
                        bench_depth,
                        active_noise_model.as_ref(),
                        &noise_type,
                        noise_rate,
                    )
                } else {
                    run_single_benchmark_sv(
                        bench,
                        n,
                        num_threads,
                        &circuit,
                        repeats,
                        warmup,
                        export_state,
                        bench_depth,
                        active_noise_model.as_ref(),
                        &noise_type,
                        noise_rate,
                    )
                };

                if !json_output {
                    println!(
                        "{:<16} | {:<8} | {:<8} | {:<8} | {:<12.3} | {:<10.3} | {:<9.2} Mop/s | {:<7.2} GB/s | {:<8.2}",
                        res.benchmark,
                        res.num_qubits,
                        res.num_threads,
                        res.num_gates,
                        res.mean_time_ms,
                        res.std_dev_ms,
                        res.throughput_mops,
                        res.effective_bandwidth_gbps,
                        res.memory_mb
                    );
                }

                results.push(res);
            }
        }
    }

    if json_output {
        println!("{}", serde_json::to_string_pretty(&results).unwrap());
    } else {
        println!(
            "=========================================================================================================="
        );
        println!("Benchmark completed successfully.");
    }
}
