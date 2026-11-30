use num_complex::Complex;
use qurasp::backends::sim_backend::ir_to_hir_ops;
use qurasp::cpu::backend::backend::Backend;
use qurasp::cpu::backend::quantum_backend::QuantumBackend;
use qurasp::cpu::engine::{cpu_cost_model, fuse_gates};
use qurasp::cpu::state_vector::statevector::StateVector;
use qurasp::fusion::Fused;
use qurasp::ir::hir::HirOp;
use qurasp::{AmplitudeOutput, QuantumCircuit, SimOptions};

type C = Complex<f64>;

fn rng(seed: u64) -> impl FnMut() -> u64 {
    let mut x = seed.wrapping_mul(0x9E3779B97F4A7C15) | 1;
    move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    }
}

fn random_circuit(n: usize, gates: usize, seed: u64) -> QuantumCircuit {
    let mut next = rng(seed);
    let mut qc = QuantumCircuit::new(n as u32);
    for _ in 0..gates {
        let r = next();
        let a = (r % n as u64) as usize;
        let b = (a + 1 + (r >> 8) as usize % (n - 1)) % n;
        let c = (0..n).find(|&q| q != a && q != b).unwrap();
        let t = (r >> 20) as f64 / (1u64 << 44) as f64 * 6.0;
        match (r >> 16) % 13 {
            0 => { qc.h(a); }
            1 => { qc.rx(a, t); }
            2 => { qc.ry(a, t); }
            3 => { qc.rz(a, t); }
            4 => { qc.s(a); }
            5 => { qc.t(a); }
            6 | 7 => { qc.cx(a, b); }
            8 => { qc.cz(a, b); }
            9 | 12 => { qc.swap(a, b); }
            10 => { qc.ccx(a, b, c); }
            _ => { qc.cswap(a, b, c); }
        }
    }
    qc
}

fn ops(qc: &QuantumCircuit) -> Vec<HirOp> {
    ir_to_hir_ops(&qc.to_ir())
}

fn unfused(n: usize, ops: &[HirOp]) -> Vec<C> {
    let mut b = Backend::new(StateVector::new_zero(n));
    for op in ops {
        if let HirOp::Gate(g) = op {
            b.execute_gate(g);
        }
    }
    b.state.canonicalize();
    b.state.amplitude
}

fn fused(n: usize, ops: &[HirOp]) -> Vec<C> {
    let mut b = Backend::new(StateVector::new_zero(n));
    for f in fuse_gates(n, ops) {
        match f {
            Fused::Op(g) => b.execute_gate(&g),
            Fused::Block { qubits, u } => b.state.apply_dense(&qubits, &u),
        }
    }
    b.state.canonicalize();
    b.state.amplitude
}

fn max_diff(a: &[C], b: &[C]) -> f64 {
    a.iter().zip(b).map(|(x, y)| (x - y).norm()).fold(0.0, f64::max)
}

#[test]
fn fused_program_gives_the_same_state() {
    for seed in 0..30 {
        let n = 5 + (seed as usize % 8);
        let o = ops(&random_circuit(n, 200, seed));
        let d = max_diff(&unfused(n, &o), &fused(n, &o));
        assert!(d < 1e-12, "seed {seed}, {n} qubits: {d:e}");
    }
}

#[test]
fn fusion_uses_wide_blocks_and_fewer_passes() {
    let mut qc = QuantumCircuit::new(16);
    for l in 0..4 {
        for q in 0..16 {
            qc.ry(q, 0.3 + 0.1 * q as f64 + l as f64).rz(q, 0.2);
        }
        for q in 0..15 {
            qc.cx(q, q + 1);
        }
    }
    let o = ops(&qc);
    let prog = fuse_gates(16, &o);
    let widest = prog.iter().map(|f| if let Fused::Block { qubits, .. } = f { qubits.len() } else { 1 }).max().unwrap();
    assert_eq!(widest, cpu_cost_model().max_width());
    assert!(prog.len() * 4 < o.len(), "{} passes for {} gates", prog.len(), o.len());
    assert!(max_diff(&unfused(16, &o), &fused(16, &o)) < 1e-12);
}

#[test]
fn dense_kernel_matches_reference() {
    let n = 9;
    let mut next = rng(7);
    let mut vals = rng(8);
    let mut rnd = || ((vals() >> 11) as f64 / (1u64 << 53) as f64) - 0.5;
    for k in 1..=5 {
        for trial in 0..4 {
            let dim = 1 << k;
            let u: Vec<C> = (0..dim * dim).map(|_| C::new(rnd(), rnd())).collect();
            let mut qubits: Vec<usize> = Vec::new();
            while qubits.len() < k {
                let q = (next() % n as u64) as usize;
                if !qubits.contains(&q) {
                    qubits.push(q);
                }
            }
            let mut sv = StateVector::new_zero(n);
            sv.amplitude.iter_mut().for_each(|a| *a = C::new(rnd(), rnd()));
            if trial % 2 == 1 {
                sv.virtual_swap(0, 5);
                sv.virtual_swap(2, 7);
            }
            let mut reference = sv.clone();
            reference.canonicalize();
            let mut expect = reference.amplitude.clone();
            let mask: usize = qubits.iter().map(|q| 1 << q).sum();
            for base in (0..1usize << n).filter(|i| i & mask == 0) {
                let idx: Vec<usize> = (0..dim)
                    .map(|j| base + qubits.iter().enumerate().map(|(b, q)| (j >> b & 1) << q).sum::<usize>())
                    .collect();
                for r in 0..dim {
                    expect[idx[r]] = (0..dim).map(|c| u[r * dim + c] * reference.amplitude[idx[c]]).sum();
                }
            }
            sv.apply_dense(&qubits, &u);
            sv.canonicalize();
            assert!(max_diff(&sv.amplitude, &expect) < 1e-12, "k {k} trial {trial}");
        }
    }
}

#[test]
fn simulate_with_fusion_matches() {
    let qc = random_circuit(15, 300, 99);
    let o = ops(&qc);
    let r = qc.simulate_with(0, &SimOptions::new().optimize(false).amplitudes(AmplitudeOutput::Full));
    let got: Vec<C> = r.amplitudes.iter().map(|a| C::new(a.real, a.imag)).collect();
    assert!(max_diff(&got, &unfused(15, &o)) < 1e-10);
}
