#[path = "../../paper_bench/workloads.rs"]
mod workloads;

use num_complex::Complex;
use qurasp::backends::{simulate_statevector_noisy_with, SimOptions};
use qurasp::cpu::density_matrix::density_matrix::DensityMatrix;
use qurasp::cpu::engine::{evolve_density_matrix, evolve_statevector, FUSION_ENV};
use qurasp::cpu::state_vector::statevector::StateVector;
use qurasp::ir::hir::{GateKind, HirCircuit, HirMeasure, HirOp};
use qurasp::ir::ir::{IROp, IR};
use qurasp::noise::channel::KrausChannel1Q;
use qurasp::noise::noise_model::NoiseModel;
use qurasp::pass_manager::passmanager::passmanager;
use rayon::ThreadPoolBuilder;
use std::f64::consts::PI;
use std::fmt::Write as _;
use std::fs;
use std::time::Instant;
use workloads::*;

type C = Complex<f64>;

fn g(kind: GateKind, t: Vec<usize>, c: Vec<usize>, p: Vec<f64>) -> HirOp {
    HirCircuit::hir_rep(kind, t, c, p)
}

fn set_fusion(on: bool) {
    unsafe { std::env::set_var(FUSION_ENV, if on { "1" } else { "0" }) }
}

fn circuit(name: &str, n: usize) -> Vec<HirOp> {
    match name {
        "qft" => build_qft_circuit(n),
        "hea" => build_hea_circuit(n, 10, 42),
        "rqc" => build_rqc_circuit(n, 10, 42),
        "ghz" => build_ghz_circuit(n),
        other => panic!("unknown circuit {other}"),
    }
}

fn inverse(ops: &[HirOp]) -> Vec<HirOp> {
    ops.iter()
        .rev()
        .filter_map(|op| match op {
            HirOp::Gate(x) => {
                let mut y = x.clone();
                match x.kind {
                    GateKind::RX | GateKind::RY | GateKind::RZ => y.params = x.params.iter().map(|a| -a).collect(),
                    GateKind::T if x.controls.is_empty() => {
                        y.kind = GateKind::RZ;
                        y.params = vec![-PI / 4.0];
                    }
                    GateKind::S if x.controls.is_empty() => {
                        y.kind = GateKind::RZ;
                        y.params = vec![-PI / 2.0];
                    }
                    GateKind::H | GateKind::X | GateKind::Y | GateKind::Z | GateKind::CX | GateKind::CZ
                    | GateKind::SWAP | GateKind::CSWAP | GateKind::I => {}
                    k => panic!("no inverse implemented for {k:?}"),
                }
                Some(HirOp::Gate(y))
            }
            HirOp::Measure(_) => None,
        })
        .collect()
}

fn amps(sv: &StateVector) -> Vec<C> {
    (0..1usize << sv.n).map(|i| sv.logical_amplitude(i)).collect()
}

fn aligned_max_diff(a: &[C], b: &[C]) -> f64 {
    let ov: C = a.iter().zip(b).map(|(x, y)| y.conj() * x).sum();
    let ph = if ov.norm() > 0.0 { ov / ov.norm() } else { C::new(1.0, 0.0) };
    a.iter().zip(b).map(|(x, y)| (x - y * ph).norm()).fold(0.0, f64::max)
}

fn fidelity(a: &[C], b: &[C]) -> f64 {
    let ov: C = a.iter().zip(b).map(|(x, y)| y.conj() * x).sum();
    ov.norm_sqr()
}

fn norm_err(a: &[C]) -> f64 {
    (a.iter().map(|x| x.norm_sqr()).sum::<f64>() - 1.0).abs()
}

fn run_sv(n: usize, ops: &[HirOp], threads: usize) -> Vec<C> {
    let pool = ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
    pool.install(|| amps(&evolve_statevector(n, ops)))
}

fn is_psd(dm: &DensityMatrix) -> bool {
    let d = dm.dim();
    let eps = 1e-10;
    let mut l = vec![C::new(0.0, 0.0); d * d];
    for j in 0..d {
        let mut s = dm.data[j * d + j] + eps;
        for k in 0..j {
            s -= l[j * d + k] * l[j * d + k].conj();
        }
        if s.re <= 0.0 {
            return false;
        }
        let ljj = s.re.sqrt();
        l[j * d + j] = C::new(ljj, 0.0);
        for i in (j + 1)..d {
            let mut s = dm.data[i * d + j];
            for k in 0..j {
                s -= l[i * d + k] * l[j * d + k].conj();
            }
            l[i * d + j] = s / ljj;
        }
    }
    true
}

fn hermitian_err(dm: &DensityMatrix) -> f64 {
    let d = dm.dim();
    let mut m: f64 = 0.0;
    for i in 0..d {
        for j in 0..d {
            m = m.max((dm.data[i * d + j] - dm.data[j * d + i].conj()).norm());
        }
    }
    m
}

struct Report {
    out: String,
    md: String,
    worst: Vec<(String, f64, f64)>,
}

impl Report {
    fn check(&mut self, name: &str, value: f64, tol: f64) {
        self.worst.push((name.to_string(), value, tol));
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let get = |k: &str| args.iter().position(|a| a == k).and_then(|i| args.get(i + 1)).cloned();
    let max_q: usize = get("--max-qubits").and_then(|v| v.parse().ok()).unwrap_or(24);
    let out = get("--out").unwrap_or_else(|| "results_validation".into());
    let all = rayon::current_num_threads();
    fs::create_dir_all(&out).expect("cannot create output folder");
    let mut r = Report { out: out.clone(), md: String::new(), worst: Vec::new() };
    let t0 = Instant::now();
    println!("QuRASP validation | up to {max_q} qubits | {all} threads | output {out}/");

    analytic(&mut r, max_q);
    mirror(&mut r, max_q, all);
    equivalence(&mut r, max_q.min(20), all);
    invariants(&mut r);
    noise_channels(&mut r);
    trajectories(&mut r);

    let mut s = String::from("# QuRASP validation summary\n\n| check | worst value | tolerance | result |\n|---|---|---|---|\n");
    let mut failed = 0;
    for (name, v, tol) in &r.worst {
        let ok = *v <= *tol;
        failed += (!ok) as usize;
        let _ = writeln!(s, "| {name} | {v:.3e} | {tol:.0e} | {} |", if ok { "PASS" } else { "FAIL" });
    }
    s.push_str(&r.md);
    let _ = writeln!(s, "\nTotal time: {:.1} s", t0.elapsed().as_secs_f64());
    fs::write(format!("{}/summary.md", r.out), &s).unwrap();
    println!("\n{s}");
    if failed > 0 {
        println!("{failed} check(s) FAILED");
        std::process::exit(1);
    }
    println!("All checks passed.");
}

fn analytic(r: &mut Report, max_q: usize) {
    println!("\n[1] Analytic states");
    let mut csv = String::from("test,num_qubits,max_abs_error,norm_error\n");
    let sizes: Vec<usize> = [4, 8, 12, 16, 20, 24, 28].into_iter().filter(|&n| n <= max_q).collect();
    let (mut w_ghz, mut w_qft, mut w_inv) = (0.0f64, 0.0f64, 0.0f64);
    for &n in &sizes {
        set_fusion(true);
        let a = run_sv(n, &build_ghz_circuit(n), rayon::current_num_threads());
        let h = std::f64::consts::FRAC_1_SQRT_2;
        let last = (1usize << n) - 1;
        let e = a
            .iter()
            .enumerate()
            .map(|(i, x)| (x - C::new(if i == 0 || i == last { h } else { 0.0 }, 0.0)).norm())
            .fold(0.0, f64::max);
        w_ghz = w_ghz.max(e);
        let _ = writeln!(csv, "ghz,{n},{e:.3e},{:.3e}", norm_err(&a));
        println!("  GHZ        {n:>2} qubits  max error {e:.2e}");
    }
    for &n in sizes.iter().filter(|&&n| n <= 20) {
        let dim = 1usize << n;
        let x = (0x5a5a5a5a_usize) & (dim - 1);
        let mut ops: Vec<HirOp> = (0..n).filter(|q| (x >> q) & 1 == 1).map(|q| g(GateKind::X, vec![q], vec![], vec![])).collect();
        ops.extend(build_qft_circuit(n));
        set_fusion(true);
        let a = run_sv(n, &ops, rayon::current_num_threads());
        let rev = |k: usize| (0..n).fold(0usize, |acc, b| acc | (((k >> b) & 1) << (n - 1 - b)));
        let norm = 1.0 / (dim as f64).sqrt();
        let rx = rev(x);
        let exp: Vec<C> = (0..dim)
            .map(|k| C::from_polar(norm, 2.0 * PI * ((rx as u128 * rev(k) as u128) % dim as u128) as f64 / dim as f64))
            .collect();
        let best = aligned_max_diff(&a, &exp);
        w_qft = w_qft.max(best);
        let _ = writeln!(csv, "qft_basis_state,{n},{best:.3e},{:.3e}", norm_err(&a));
        println!("  QFT|x>     {n:>2} qubits  max error {best:.2e}");

        let mut ops = build_qft_circuit(n);
        let inv = inverse(&ops);
        ops.extend(inv);
        let a = run_sv(n, &ops, rayon::current_num_threads());
        let e = (1.0 - a[0].norm_sqr()).abs();
        w_inv = w_inv.max(e);
        let _ = writeln!(csv, "qft_then_inverse,{n},{e:.3e},{:.3e}", norm_err(&a));
        println!("  QFT.QFT^-1 {n:>2} qubits  1 - P(0) {e:.2e}");
    }
    fs::write(format!("{}/analytic.csv", r.out), csv).unwrap();
    r.check("GHZ amplitudes (max abs error)", w_ghz, 1e-12);
    r.check("QFT of a basis state (max abs error)", w_qft, 1e-10);
    r.check("QFT followed by inverse QFT (1 - P(0))", w_inv, 1e-10);
}

fn mirror(r: &mut Report, max_q: usize, all: usize) {
    println!("\n[2] Mirror circuits U then U^-1 (optimizer + fusion, all threads)");
    let mut csv = String::from("circuit,num_qubits,gates,return_probability_error,norm_error,seconds\n");
    let mut worst = 0.0f64;
    set_fusion(true);
    for name in ["qft", "hea", "rqc"] {
        for n in (12..=max_q).step_by(4) {
            let u = circuit(name, n);
            let mut ops = passmanager(u.clone(), n);
            ops.extend(passmanager(inverse(&u), n));
            let t = Instant::now();
            let a = run_sv(n, &ops, all);
            let secs = t.elapsed().as_secs_f64();
            let e = (1.0 - a[0].norm_sqr()).abs();
            worst = worst.max(e);
            let _ = writeln!(csv, "{name},{n},{},{e:.3e},{:.3e},{secs:.2}", ops.len(), norm_err(&a));
            println!("  {name:<4} {n:>2} qubits  1 - P(0) {e:.2e}  ({secs:.1} s)");
        }
    }
    fs::write(format!("{}/mirror.csv", r.out), csv).unwrap();
    r.check("Mirror circuits (1 - return probability)", worst, 1e-10);
}

fn equivalence(r: &mut Report, n_max: usize, all: usize) {
    println!("\n[3] Execution paths give the same state (reference: no optimizer, no fusion, 1 thread)");
    let mut csv = String::from("circuit,num_qubits,variant,infidelity,max_abs_diff_phase_aligned\n");
    let mut worst = 0.0f64;
    for name in ["qft", "hea", "rqc"] {
        for n in [16usize, 20].into_iter().filter(|&n| n <= n_max) {
            let raw = circuit(name, n);
            set_fusion(false);
            let reference = run_sv(n, &raw, 1);
            let variants: Vec<(&str, Vec<C>)> = vec![
                ("fusion", {
                    set_fusion(true);
                    run_sv(n, &raw, 1)
                }),
                ("optimizer", {
                    set_fusion(false);
                    run_sv(n, &passmanager(raw.clone(), n), 1)
                }),
                ("optimizer+fusion", {
                    set_fusion(true);
                    run_sv(n, &passmanager(raw.clone(), n), 1)
                }),
                ("optimizer+fusion, all threads", {
                    set_fusion(true);
                    run_sv(n, &passmanager(raw.clone(), n), all)
                }),
            ];
            for (v, a) in variants {
                let inf = (1.0 - fidelity(&a, &reference)).abs();
                let d = aligned_max_diff(&a, &reference);
                worst = worst.max(d);
                let _ = writeln!(csv, "{name},{n},{v},{inf:.3e},{d:.3e}");
                println!("  {name:<4} {n:>2} qubits  {v:<30} max diff {d:.2e}");
            }
        }
    }
    set_fusion(true);
    fs::write(format!("{}/equivalence.csv", r.out), csv).unwrap();
    r.check("Fusion / optimizer / threads vs reference (max amplitude diff)", worst, 1e-10);
}

fn invariants(r: &mut Report) {
    println!("\n[4] Density matrix invariants and state vector consistency");
    let mut csv = String::from("circuit,num_qubits,noise,trace_error,hermitian_error,purity,psd,sv_dm_infidelity\n");
    let (mut wt, mut wh, mut bad_psd, mut wsd) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let mut nm = NoiseModel::new();
    nm.add_all_qubit_depolarizing(0.01).add_all_qubit_amplitude_damping(0.02).add_all_qubit_depolarizing_2q(0.02);
    for name in ["qft", "hea", "rqc"] {
        for n in [4usize, 6, 8] {
            let ops = circuit(name, n);
            for noisy in [false, true] {
                let dm = evolve_density_matrix(n, &ops, if noisy { Some(&nm) } else { None });
                let te = (dm.trace() - 1.0).norm();
                let he = hermitian_err(&dm);
                let pu = dm.purity();
                let psd = is_psd(&dm);
                let sd = if noisy {
                    f64::NAN
                } else {
                    set_fusion(false);
                    let sv = evolve_statevector(n, &ops);
                    (1.0 - dm.fidelity_with_state(&sv)).abs()
                };
                wt = wt.max(te);
                wh = wh.max(he);
                if !psd || pu > 1.0 + 1e-12 || (!noisy && (pu - 1.0).abs() > 1e-10) {
                    bad_psd = 1.0;
                }
                if !noisy {
                    wsd = wsd.max(sd);
                }
                let _ = writeln!(csv, "{name},{n},{noisy},{te:.3e},{he:.3e},{pu:.12},{psd},{sd:.3e}");
                println!("  {name:<4} {n} qubits noise={noisy:<5} trace err {te:.1e}  herm err {he:.1e}  purity {pu:.6}  PSD {psd}");
            }
        }
    }
    set_fusion(true);
    fs::write(format!("{}/invariants.csv", r.out), csv).unwrap();
    r.check("Density matrix trace error", wt, 1e-12);
    r.check("Density matrix Hermiticity error", wh, 1e-12);
    r.check("Positive semidefinite, purity <= 1 (0 = all pass)", bad_psd, 0.0);
    r.check("Noiseless density matrix vs state vector (1 - F)", wsd, 1e-10);
}

fn single_qubit_dm(prep: &[HirOp], steps: usize, nm: &NoiseModel) -> DensityMatrix {
    let mut ops = prep.to_vec();
    ops.extend((0..steps).map(|_| g(GateKind::RZ, vec![0], vec![], vec![0.0])));
    evolve_density_matrix(1, &ops, Some(nm))
}

fn noise_channels(r: &mut Report) {
    println!("\n[5] Noise channels vs closed-form solutions (one qubit, k noisy idle steps)");
    let mut csv = String::from("channel,quantity,step,simulated,exact,abs_error\n");
    let mut worst = 0.0f64;
    let x = vec![g(GateKind::X, vec![0], vec![], vec![])];
    let h = vec![g(GateKind::H, vec![0], vec![], vec![])];
    let (gamma, lambda, p) = (0.05, 0.05, 0.03);
    let (t1, t2, dt) = (50.0, 30.0, 1.0);
    let mut models: Vec<(&str, &str, Vec<HirOp>, NoiseModel, Box<dyn Fn(usize) -> f64>)> = Vec::new();
    let mut m = NoiseModel::new();
    m.add_all_qubit_amplitude_damping(gamma);
    models.push(("amplitude_damping", "P(1)", x.clone(), m, Box::new(move |k| (1.0 - gamma).powi(k as i32 + 1))));
    let mut m = NoiseModel::new();
    m.add_all_qubit_phase_damping(lambda);
    models.push(("phase_damping", "|rho01|", h.clone(), m, Box::new(move |k| 0.5 * (1.0 - lambda).powf((k as f64 + 1.0) / 2.0))));
    let mut m = NoiseModel::new();
    m.add_all_qubit_channel(KrausChannel1Q::depolarizing(p));
    models.push(("depolarizing", "<Z>", vec![], m, Box::new(move |k| (1.0 - 4.0 * p / 3.0).powi(k as i32))));
    let mut m = NoiseModel::new();
    m.add_all_qubit_thermal_relaxation(t1, t2, dt);
    models.push(("thermal_relaxation", "P(1)", x.clone(), m, Box::new(move |k| (-(k as f64 + 1.0) * dt / t1).exp())));
    let mut m = NoiseModel::new();
    m.add_all_qubit_thermal_relaxation(t1, t2, dt);
    models.push(("thermal_relaxation", "|rho01|", h.clone(), m, Box::new(move |k| 0.5 * (-(k as f64 + 1.0) * dt / t2).exp())));
    for (ch, qty, prep, nm, exact) in &models {
        let mut w = 0.0f64;
        for k in 0..=40 {
            let dm = single_qubit_dm(prep, k, nm);
            let sim = match *qty {
                "P(1)" => dm.data[3].re,
                "|rho01|" => dm.data[1].norm(),
                _ => dm.data[0].re - dm.data[3].re,
            };
            let ex = exact(k);
            let e = (sim - ex).abs();
            w = w.max(e);
            let _ = writeln!(csv, "{ch},{qty},{k},{sim:.15},{ex:.15},{e:.3e}");
        }
        worst = worst.max(w);
        println!("  {ch:<19} {qty:<8} max error over 40 steps {w:.2e}");
    }
    fs::write(format!("{}/noise_channels.csv", r.out), csv).unwrap();
    r.check("Noise channels vs closed form (max abs error)", worst, 1e-12);
}

fn trajectories(r: &mut Report) {
    println!("\n[6] Monte Carlo trajectories converge to the exact density matrix");
    let n = 4;
    let mut ops = vec![
        g(GateKind::H, vec![0], vec![], vec![]),
        g(GateKind::CX, vec![1], vec![0], vec![]),
        g(GateKind::RY, vec![2], vec![], vec![0.7]),
        g(GateKind::CX, vec![2], vec![1], vec![]),
        g(GateKind::RX, vec![3], vec![], vec![1.1]),
        g(GateKind::CX, vec![3], vec![2], vec![]),
        g(GateKind::H, vec![1], vec![], vec![]),
    ];
    let mut nm = NoiseModel::new();
    nm.add_all_qubit_depolarizing(0.05).add_all_qubit_amplitude_damping(0.05).add_all_qubit_depolarizing_2q(0.05);
    let probs = evolve_density_matrix(n, &ops, Some(&nm)).diagonal_probabilities();
    for q in 0..n {
        ops.push(HirOp::Measure(HirMeasure { qubit: q as u32, cbit: q as u32 }));
    }
    let ir = IR {
        num_qubits: n as u32,
        num_cbits: n as u32,
        ops: ops
            .iter()
            .map(|o| match o {
                HirOp::Gate(x) => IROp::Gate {
                    kind: x.kind,
                    targets: x.targets.iter().map(|&q| q as u32).collect(),
                    controls: x.controls.iter().map(|&q| q as u32).collect(),
                    params: x.params.clone(),
                },
                HirOp::Measure(m) => IROp::Measure { qubit: m.qubit, cbit: m.cbit },
            })
            .collect(),
    };
    let key_to_index = |k: &str, msb_first: bool| -> usize {
        let bits: Vec<u8> = k.bytes().filter(|b| *b == b'0' || *b == b'1').collect();
        bits.iter().enumerate().fold(0, |acc, (i, b)| {
            let pos = if msb_first { bits.len() - 1 - i } else { i };
            acc | (((b - b'0') as usize) << pos)
        })
    };
    let tvd = |counts: &std::collections::BTreeMap<String, usize>, shots: usize, msb: bool| -> f64 {
        let mut f = vec![0.0; 1 << n];
        for (k, c) in counts {
            f[key_to_index(k, msb)] += *c as f64 / shots as f64;
        }
        0.5 * f.iter().zip(&probs).map(|(a, b)| (a - b).abs()).sum::<f64>()
    };
    let probe = simulate_statevector_noisy_with(&ir, 200_000, &nm, &SimOptions::new().seed(1).optimize(false));
    let c = probe.counts.as_ref().unwrap();
    let msb = tvd(c, 200_000, true) < tvd(c, 200_000, false);
    let mut csv = String::from("shots,mean_tvd,expected_scale\n");
    let mut pts = Vec::new();
    for &shots in &[100usize, 316, 1_000, 3_162, 10_000, 31_623, 100_000] {
        let seeds = 10;
        let mean = (0..seeds)
            .map(|s| {
                let res = simulate_statevector_noisy_with(&ir, shots, &nm, &SimOptions::new().seed(100 + s).optimize(false));
                tvd(res.counts.as_ref().unwrap(), shots, msb)
            })
            .sum::<f64>()
            / seeds as f64;
        pts.push(((shots as f64).ln(), mean.ln()));
        let _ = writeln!(csv, "{shots},{mean:.6e},{:.6e}", 1.0 / (shots as f64).sqrt());
        println!("  {shots:>7} trajectories  mean total variation distance {mean:.2e}");
    }
    let (mx, my) = (pts.iter().map(|p| p.0).sum::<f64>() / pts.len() as f64, pts.iter().map(|p| p.1).sum::<f64>() / pts.len() as f64);
    let slope = pts.iter().map(|p| (p.0 - mx) * (p.1 - my)).sum::<f64>() / pts.iter().map(|p| (p.0 - mx).powi(2)).sum::<f64>();
    println!("  log-log slope {slope:.3} (statistical convergence expects -0.5)");
    let _ = writeln!(csv, "# slope,{slope:.4}");
    fs::write(format!("{}/trajectories.csv", r.out), csv).unwrap();
    r.check("Trajectory convergence slope (|slope + 0.5|)", (slope + 0.5).abs(), 0.1);
    let _ = writeln!(r.md, "\nTrajectory convergence: total variation distance falls with slope {slope:.3} on a log-log scale (expected -0.5).");
}
