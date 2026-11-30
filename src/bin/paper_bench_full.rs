#[path = "../../paper_bench/workloads.rs"]
mod workloads;

use qurasp::cpu::engine::{evolve_density_matrix, evolve_statevector, fuse_gates, FUSION_ENV, FUSION_MIN_QUBITS};
use qurasp::ir::hir::HirOp;
use qurasp::noise::noise_model::NoiseModel;
use qurasp::pass_manager::passmanager::passmanager;
use rayon::ThreadPoolBuilder;
use std::io::Write;
use std::time::Instant;
use workloads::*;

fn peak_rss_mb() -> f64 {
    std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| s.lines().find(|l| l.starts_with("VmHWM:")).map(|l| l.to_string()))
        .and_then(|l| l.split_whitespace().nth(1).and_then(|v| v.parse::<f64>().ok()))
        .map(|kb| kb / 1024.0)
        .unwrap_or(0.0)
}

fn build(name: &str, n: usize, depth: usize, micro: usize) -> (Vec<HirOp>, usize) {
    match name {
        "qft" => (build_qft_circuit(n), n),
        "rqc" => (build_rqc_circuit(n, depth, 42), depth),
        "hea" => (build_hea_circuit(n, depth, 42), depth),
        "ghz" => (build_ghz_circuit(n), n),
        "micro1q" => (build_micro_circuit(n, micro, false), micro),
        "micro2q" => (build_micro_circuit(n, micro, true), micro),
        other => panic!("unknown circuit '{other}'"),
    }
}

fn gate_count(ops: &[HirOp]) -> usize {
    ops.iter().filter(|o| matches!(o, HirOp::Gate(_))).count()
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let opt = |names: &[&str]| {
        args.iter().position(|a| names.contains(&a.as_str())).and_then(|i| args.get(i + 1)).cloned()
    };
    let flag = |name: &str| args.iter().any(|a| a == name);
    let list = |s: Option<String>| -> Option<Vec<usize>> {
        s.map(|v| v.split(',').filter_map(|x| x.trim().parse().ok()).collect())
    };

    let dm = opt(&["-r", "--representation"]).is_some_and(|r| r.starts_with("density"));
    let circuits: Vec<String> = match opt(&["--circuit"]).as_deref() {
        None | Some("all") => ["qft", "rqc", "hea", "ghz", "micro1q", "micro2q"].map(String::from).to_vec(),
        Some(c) => vec![c.to_string()],
    };
    let qubits = list(opt(&["--qubits"])).unwrap_or_else(|| if dm { vec![2, 4, 6, 8, 10, 12] } else { vec![10, 14, 18, 22] });
    let threads = list(opt(&["--threads"])).unwrap_or_else(|| vec![rayon::current_num_threads()]);
    let num = |name: &str, d: usize| opt(&[name]).and_then(|v| v.parse().ok()).unwrap_or(d);
    let (depth, micro, repeats, warmup) = (num("--depth", 10), num("--micro-gates", 200), num("--repeats", 5), num("--warmup", 1));
    let noise_rate: f64 = opt(&["--noise-rate"]).and_then(|v| v.parse().ok()).unwrap_or(0.001);
    let noisy = opt(&["--noise"]).is_some_and(|n| n.starts_with("depol"));
    let no_opt = flag("--no-opt");
    let no_fusion = flag("--no-fusion");
    let csv_path = opt(&["--csv"]);
    if no_fusion {
        unsafe { std::env::set_var(FUSION_ENV, "0") };
    }
    let noise = noisy.then(|| {
        let mut nm = NoiseModel::new();
        nm.add_all_qubit_depolarizing(noise_rate);
        nm.add_all_qubit_depolarizing_2q(2.0 * noise_rate);
        nm
    });

    let mut csv = csv_path.as_ref().map(|p| {
        let new = !std::path::Path::new(p).exists();
        let mut f = std::fs::OpenOptions::new().create(true).append(true).open(p).expect("cannot open CSV");
        if new {
            writeln!(f, "simulator,representation,benchmark,num_qubits,num_threads,num_gates,gates_before_opt,optimized,fusion,passes,depth,repeats,mean_time_ms,std_dev_ms,min_time_ms,max_time_ms,memory_mb,peak_rss_mb,total_probability,noise_model,noise_rate").unwrap();
        }
        f
    });

    let rep = if dm { "density_matrix" } else { "statevector" };
    println!("QuRASP | {rep} | optimizer {} | fusion {} | noise {} | {repeats} repeats, {warmup} warm-up",
        if no_opt || noisy { "off" } else { "on" }, if no_fusion || dm { "off" } else { "on" },
        if noisy { format!("depolarizing p={noise_rate} (2p on 2-qubit gates)") } else { "none".into() });
    println!("{:<9} {:>6} {:>7} {:>7} {:>7} {:>13} {:>10} {:>10}", "circuit", "qubits", "threads", "gates", "passes", "mean (ms)", "std (ms)", "mem (MB)");

    for name in &circuits {
        for &n in &qubits {
            let (raw, d) = build(name, n, depth, micro);
            let optimized = !no_opt && !noisy;
            let ops = if optimized { passmanager(raw.clone(), n) } else { raw.clone() };
            let fusion_on = !dm && !no_fusion && n >= FUSION_MIN_QUBITS;
            let passes = if fusion_on { fuse_gates(n, &ops).len() } else { gate_count(&ops) };
            for &t in &threads {
                let pool = ThreadPoolBuilder::new().num_threads(t).build().expect("thread pool");
                let (times, prob) = pool.install(|| {
                    let once = || -> (f64, f64) {
                        let start = Instant::now();
                        if dm {
                            let rho = evolve_density_matrix(n, &ops, noise.as_ref());
                            let ms = start.elapsed().as_secs_f64() * 1e3;
                            let dim = 1usize << n;
                            (ms, (0..dim).map(|i| rho.data[i * dim + i].re).sum())
                        } else {
                            let sv = evolve_statevector(n, &ops);
                            let ms = start.elapsed().as_secs_f64() * 1e3;
                            (ms, sv.amplitude.iter().map(|a| a.norm_sqr()).sum())
                        }
                    };
                    for _ in 0..warmup {
                        once();
                    }
                    let mut times = Vec::with_capacity(repeats);
                    let mut prob = 0.0;
                    for _ in 0..repeats.max(1) {
                        let (ms, p) = once();
                        times.push(ms);
                        prob = p;
                    }
                    (times, prob)
                });
                let mean = times.iter().sum::<f64>() / times.len() as f64;
                let std = if times.len() > 1 {
                    (times.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (times.len() - 1) as f64).sqrt()
                } else {
                    0.0
                };
                let min = times.iter().cloned().fold(f64::INFINITY, f64::min);
                let max = times.iter().cloned().fold(0.0, f64::max);
                let mem = if dm { (1u64 << (2 * n)) as f64 * 16.0 } else { (1u64 << n) as f64 * 16.0 } / (1024.0 * 1024.0);
                println!("{:<9} {:>6} {:>7} {:>7} {:>7} {:>13.3} {:>10.3} {:>10.2}", name, n, t, gate_count(&ops), passes, mean, std, mem);
                if let Some(f) = csv.as_mut() {
                    writeln!(f, "QuRASP-full,{rep},{name},{n},{t},{},{},{optimized},{fusion_on},{passes},{d},{},{mean},{std},{min},{max},{mem},{},{prob:.12},{},{noise_rate}",
                        gate_count(&ops), gate_count(&raw), times.len(), peak_rss_mb(),
                        if noisy { "depolarizing" } else { "none" }).unwrap();
                }
            }
        }
    }
}
