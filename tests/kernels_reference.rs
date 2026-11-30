use num_complex::Complex;
use qurasp::backend::backend::QuantumState;
use qurasp::density_matrix::density_matrix::DensityMatrix;
use qurasp::noise::channel::{KrausChannel1Q, KrausChannel2Q};
use qurasp::state_vector::statevector::StateVector;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

type C = Complex<f64>;
const N: usize = 4;
const DIM: usize = 1 << N;

fn c(re: f64, im: f64) -> C {
    Complex::new(re, im)
}

fn random_state(rng: &mut StdRng) -> Vec<C> {
    let mut v: Vec<C> = (0..DIM).map(|_| c(rng.r#gen::<f64>() - 0.5, rng.r#gen::<f64>() - 0.5)).collect();
    let norm: f64 = v.iter().map(|a| a.norm_sqr()).sum::<f64>().sqrt();
    v.iter_mut().for_each(|a| *a /= norm);
    v
}

fn random_dm(rng: &mut StdRng) -> Vec<C> {
    let mut rho = vec![c(0., 0.); DIM * DIM];
    let w = [0.5, 0.3, 0.2];
    for wk in w {
        let v = random_state(rng);
        for i in 0..DIM {
            for j in 0..DIM {
                rho[i * DIM + j] += v[i] * v[j].conj() * wk;
            }
        }
    }
    rho
}

fn full_op(u: &[C], qubits: &[usize], controls: &[usize]) -> Vec<C> {
    let k = qubits.len();
    let sub = 1 << k;
    let mut m = vec![c(0., 0.); DIM * DIM];
    for col in 0..DIM {
        let ctrl_ok = controls.iter().all(|&q| (col >> q) & 1 == 1);
        if !ctrl_ok {
            m[col * DIM + col] = c(1., 0.);
            continue;
        }
        let mut sc = 0;
        for (j, &q) in qubits.iter().enumerate() {
            sc |= ((col >> q) & 1) << j;
        }
        for sr in 0..sub {
            let mut row = col;
            for (j, &q) in qubits.iter().enumerate() {
                row = (row & !(1 << q)) | (((sr >> j) & 1) << q);
            }
            m[row * DIM + col] += u[sr * sub + sc];
        }
    }
    m
}

fn matvec(m: &[C], v: &[C]) -> Vec<C> {
    (0..DIM).map(|r| (0..DIM).map(|k| m[r * DIM + k] * v[k]).sum()).collect()
}

fn conj_by(m: &[C], rho: &[C]) -> Vec<C> {
    let mut tmp = vec![c(0., 0.); DIM * DIM];
    for i in 0..DIM {
        for j in 0..DIM {
            tmp[i * DIM + j] = (0..DIM).map(|k| m[i * DIM + k] * rho[k * DIM + j]).sum();
        }
    }
    let mut out = vec![c(0., 0.); DIM * DIM];
    for i in 0..DIM {
        for j in 0..DIM {
            out[i * DIM + j] = (0..DIM).map(|k| tmp[i * DIM + k] * m[j * DIM + k].conj()).sum();
        }
    }
    out
}

fn close(a: &[C], b: &[C], what: &str) {
    for i in 0..a.len() {
        assert!((a[i] - b[i]).norm() < 1e-12, "{what}: index {i}: {} vs {}", a[i], b[i]);
    }
}

fn h() -> [C; 4] {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    [c(s, 0.), c(s, 0.), c(s, 0.), c(-s, 0.)]
}
fn x() -> [C; 4] {
    [c(0., 0.), c(1., 0.), c(1., 0.), c(0., 0.)]
}
fn y() -> [C; 4] {
    [c(0., 0.), c(0., -1.), c(0., 1.), c(0., 0.)]
}
fn z() -> [C; 4] {
    [c(1., 0.), c(0., 0.), c(0., 0.), c(-1., 0.)]
}
fn s() -> [C; 4] {
    [c(1., 0.), c(0., 0.), c(0., 0.), c(0., 1.)]
}
fn t() -> [C; 4] {
    let r = std::f64::consts::FRAC_1_SQRT_2;
    [c(1., 0.), c(0., 0.), c(0., 0.), c(r, r)]
}
fn rx(th: f64) -> [C; 4] {
    let (co, si) = ((th / 2.).cos(), (th / 2.).sin());
    [c(co, 0.), c(0., -si), c(0., -si), c(co, 0.)]
}
fn ry(th: f64) -> [C; 4] {
    let (co, si) = ((th / 2.).cos(), (th / 2.).sin());
    [c(co, 0.), c(-si, 0.), c(si, 0.), c(co, 0.)]
}
fn rz(th: f64) -> [C; 4] {
    [Complex::from_polar(1., -th / 2.), c(0., 0.), c(0., 0.), Complex::from_polar(1., th / 2.)]
}
fn swap4() -> [C; 16] {
    let mut m = [c(0., 0.); 16];
    for (r, col) in [(0, 0), (1, 2), (2, 1), (3, 3)] {
        m[r * 4 + col] = c(1., 0.);
    }
    m
}
fn random_u4(rng: &mut StdRng) -> [C; 16] {
    let a = full_op(&ry(rng.r#gen::<f64>() * 6.), &[0], &[]);
    let _ = a;
    let mut m = [c(0., 0.); 16];

    let mut cols: Vec<[C; 4]> = Vec::new();
    while cols.len() < 4 {
        let mut v = [c(0., 0.); 4];
        for e in v.iter_mut() {
            *e = c(rng.r#gen::<f64>() - 0.5, rng.r#gen::<f64>() - 0.5);
        }
        for u in &cols {
            let d: C = (0..4).map(|i| u[i].conj() * v[i]).sum();
            for i in 0..4 {
                v[i] -= u[i] * d;
            }
        }
        let n: f64 = v.iter().map(|e| e.norm_sqr()).sum::<f64>().sqrt();
        v.iter_mut().for_each(|e| *e /= n);
        cols.push(v);
    }
    for (j, col) in cols.iter().enumerate() {
        for i in 0..4 {
            m[i * 4 + j] = col[i];
        }
    }
    m
}

enum G {
    One(&'static str, [C; 4], usize),
    Ctrl(&'static str, [C; 4], Vec<usize>, usize),
    Two(&'static str, [C; 16], usize, usize, Vec<usize>),
}

fn gate_list(rng: &mut StdRng) -> Vec<G> {
    let th = 0.731;
    let mut g = vec![];
    for q in 0..N {
        g.push(G::One("h", h(), q));
        g.push(G::One("x", x(), q));
        g.push(G::One("y", y(), q));
        g.push(G::One("z", z(), q));
        g.push(G::One("s", s(), q));
        g.push(G::One("t", t(), q));
        g.push(G::One("rx", rx(th), q));
        g.push(G::One("ry", ry(th), q));
        g.push(G::One("rz", rz(th), q));
    }
    g.push(G::Ctrl("cx", x(), vec![0], 2));
    g.push(G::Ctrl("cx", x(), vec![3], 1));
    g.push(G::Ctrl("ccx", x(), vec![0, 3], 1));
    g.push(G::Ctrl("ccx", x(), vec![2, 1], 3));
    g.push(G::Ctrl("cz", z(), vec![1], 3));
    g.push(G::Ctrl("cz", z(), vec![3], 0));
    g.push(G::Two("swap", swap4(), 0, 3, vec![]));
    g.push(G::Two("swap", swap4(), 2, 1, vec![]));
    g.push(G::Two("cswap", swap4(), 1, 3, vec![0]));
    g.push(G::Two("cswap", swap4(), 2, 0, vec![3]));
    g.push(G::Two("u2", random_u4(rng), 0, 2, vec![]));
    g.push(G::Two("u2", random_u4(rng), 3, 1, vec![]));
    g
}

fn apply_engine<S: QuantumState>(st: &mut S, g: &G) {
    match g {
        G::One(name, u, q) => match *name {
            "h" => st.apply_h(*q),
            "x" => st.apply_x(*q),
            "y" => st.apply_y(*q),
            "z" => st.apply_z(*q),
            "s" => st.apply_s(*q),
            "t" => st.apply_t(*q),
            "rx" => st.apply_rx(*q, 0.731),
            "ry" => st.apply_ry(*q, 0.731),
            "rz" => st.apply_rz(*q, 0.731),
            _ => st.apply_unitary_1q(*q, u),
        },
        G::Ctrl(name, _, cs, tq) => match *name {
            "cz" => st.apply_cz(cs[0], *tq),
            _ => st.apply_cnot(cs, *tq),
        },
        G::Two(name, u, a, b, cs) => match *name {
            "swap" => st.apply_swap(&[*a, *b]),
            "cswap" => st.apply_cswap(cs[0], &[*a, *b]),
            _ => st.apply_unitary_2q(*a, *b, u),
        },
    }
}

fn reference_op(g: &G) -> Vec<C> {
    match g {
        G::One(_, u, q) => full_op(u, &[*q], &[]),
        G::Ctrl(_, u, cs, tq) => full_op(u, &[*tq], cs),
        G::Two(_, u, a, b, cs) => full_op(u, &[*a, *b], cs),
    }
}

fn gate_name(g: &G) -> String {
    match g {
        G::One(n, _, q) => format!("{n}({q})"),
        G::Ctrl(n, _, cs, t) => format!("{n}({cs:?}->{t})"),
        G::Two(n, _, a, b, cs) => format!("{n}({a},{b} | {cs:?})"),
    }
}

#[test]
fn statevector_gates_match_dense_reference() {
    let mut rng = StdRng::seed_from_u64(1);
    let gates = gate_list(&mut rng);
    for g in &gates {
        let v = random_state(&mut rng);
        let mut sv = StateVector::new_zero(N);
        sv.amplitude = v.clone();
        apply_engine(&mut sv, g);
        sv.canonicalize();
        close(&sv.amplitude, &matvec(&reference_op(g), &v), &gate_name(g));
    }
}

#[test]
fn statevector_gates_match_after_virtual_swaps() {
    let mut rng = StdRng::seed_from_u64(2);
    let gates = gate_list(&mut rng);
    for g in &gates {
        let v = random_state(&mut rng);
        let mut sv = StateVector::new_zero(N);
        sv.amplitude = v.clone();
        sv.virtual_swap(0, 2);
        sv.virtual_swap(1, 3);
        sv.virtual_swap(0, 1);

        let mut ref_v = v.clone();
        for (a, b) in [(0, 2), (1, 3), (0, 1)] {
            ref_v = matvec(&full_op(&swap4(), &[a, b], &[]), &ref_v);
        }

        apply_engine(&mut sv, g);
        sv.canonicalize();
        close(&sv.amplitude, &matvec(&reference_op(g), &ref_v), &gate_name(g));
    }
}

#[test]
fn whole_random_circuit_matches_reference() {
    let mut rng = StdRng::seed_from_u64(3);
    let gates = gate_list(&mut rng);
    let mut sv = StateVector::new_zero(N);
    let mut v = vec![c(0., 0.); DIM];
    v[0] = c(1., 0.);
    for _ in 0..200 {
        let g = &gates[rng.gen_range(0..gates.len())];
        apply_engine(&mut sv, g);
        v = matvec(&reference_op(g), &v);
    }
    sv.canonicalize();
    close(&sv.amplitude, &v, "200-gate random circuit");
}

#[test]
fn density_matrix_gates_match_dense_reference() {
    let mut rng = StdRng::seed_from_u64(4);
    let gates = gate_list(&mut rng);
    for g in &gates {
        let rho = random_dm(&mut rng);
        let mut dm = DensityMatrix::new_zero(N);
        dm.data = rho.clone();
        apply_engine(&mut dm, g);
        close(&dm.data, &conj_by(&reference_op(g), &rho), &format!("dm {}", gate_name(g)));
    }
}

fn kraus_reference(ops: &[Vec<C>], rho: &[C]) -> Vec<C> {
    let mut out = vec![c(0., 0.); DIM * DIM];
    for k in ops {
        let t = conj_by(k, rho);
        for i in 0..out.len() {
            out[i] += t[i];
        }
    }
    out
}

#[test]
fn one_qubit_channels_match_kraus_definition() {
    let mut rng = StdRng::seed_from_u64(5);
    let channels = vec![
        KrausChannel1Q::depolarizing(0.17),
        KrausChannel1Q::bit_flip(0.2),
        KrausChannel1Q::phase_flip(0.3),
        KrausChannel1Q::bit_phase_flip(0.25),
        KrausChannel1Q::amplitude_damping(0.35),
        KrausChannel1Q::phase_damping(0.45),
        KrausChannel1Q::thermal_relaxation(50.0, 70.0, 10.0),
        KrausChannel1Q::custom(vec![rz(0.3), ry(0.2)].into_iter().map(|mut m| {
            m.iter_mut().for_each(|e| *e *= std::f64::consts::FRAC_1_SQRT_2);
            m
        }).collect()),
    ];
    for ch in &channels {
        for q in 0..N {
            let rho = random_dm(&mut rng);
            let mut dm = DensityMatrix::new_zero(N);
            dm.data = rho.clone();
            dm.apply_noise_1q(q, ch);
            let ops: Vec<Vec<C>> = ch.operators.iter().map(|k| full_op(k, &[q], &[])).collect();
            close(&dm.data, &kraus_reference(&ops, &rho), &format!("{:?} on q{q}", ch.kind));
        }
    }
}

#[test]
fn two_qubit_channels_match_kraus_definition() {
    let mut rng = StdRng::seed_from_u64(6);
    let u = random_u4(&mut rng);
    let mut half = u;
    half.iter_mut().for_each(|e| *e *= (0.5f64).sqrt());
    let mut other = swap4();
    other.iter_mut().for_each(|e| *e *= (0.5f64).sqrt());
    let channels = vec![KrausChannel2Q::depolarizing_2q(0.21), KrausChannel2Q::custom(vec![half, other])];
    for ch in &channels {
        for (a, b) in [(0, 1), (1, 0), (0, 3), (3, 1), (2, 0)] {
            let rho = random_dm(&mut rng);
            let mut dm = DensityMatrix::new_zero(N);
            dm.data = rho.clone();
            dm.apply_noise_2q(a, b, ch);
            let ops: Vec<Vec<C>> = ch.operators.iter().map(|k| full_op(k, &[a, b], &[])).collect();
            close(&dm.data, &kraus_reference(&ops, &rho), &format!("{:?} on ({a},{b})", ch.kind));
        }
    }
}

#[test]
fn pauli_channel_fast_path_matches_kraus_sum() {
    use num_complex::Complex;
    use qurasp::density_matrix::density_matrix::DensityMatrix;
    use qurasp::noise::channel::KrausChannel1Q;

    let n = 3;
    let dim = 1 << n;
    let psi: Vec<Complex<f64>> = (0..dim)
        .map(|i| Complex::new((0.7 * i as f64 + 0.3).sin(), (1.3 * i as f64).cos()))
        .collect();
    let norm = psi.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
    let psi: Vec<_> = psi.iter().map(|z| z / norm).collect();
    let data: Vec<_> = (0..dim * dim).map(|k| psi[k / dim] * psi[k % dim].conj()).collect();
    for (px, py, pz) in [(0.1, 0.0, 0.0), (0.0, 0.2, 0.0), (0.0, 0.0, 0.3), (0.05, 0.1, 0.15), (0.25, 0.25, 0.25)] {
        let ch = KrausChannel1Q::pauli(px, py, pz);
        for q in 0..n {
            let mut fast = DensityMatrix { n, data: data.clone() };
            let mut kraus = DensityMatrix { n, data: data.clone() };
            fast.apply_noise_1q(q, &ch);
            kraus.apply_kraus_1q(q, &ch);
            let d = fast.data.iter().zip(&kraus.data).map(|(a, b)| (a - b).norm()).fold(0.0, f64::max);
            assert!(d < 1e-14, "pauli({px},{py},{pz}) on q{q}: {d:e}");
        }
    }
}
