#![allow(dead_code)]
use qurasp::ir::hir::{GateKind, HirCircuit, HirOp};
use std::f64::consts::PI;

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

pub fn build_qft_circuit(n: usize) -> Vec<HirOp> {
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

pub fn build_hea_circuit(n: usize, depth: usize, seed: u64) -> Vec<HirOp> {
    let mut circuit = Vec::new();
    let mut rng = PortableRng::new(seed);

    for _d in 0..depth {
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
