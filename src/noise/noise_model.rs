use serde::{Deserialize, Deserializer, Serialize};
use std::collections::HashMap;
use std::path::Path;

use crate::ir::hir::{GateKind, HirGate};
use crate::noise::channel::{KrausChannel1Q, KrausChannel2Q, ReadoutError};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GateNoise1Q {
    pub gate: GateKind,

    #[serde(default)]
    pub qubit: Option<usize>,
    pub channel: KrausChannel1Q,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GateNoise2Q {
    pub gate: GateKind,

    #[serde(default)]
    pub qubits: Option<(usize, usize)>,
    pub channel: KrausChannel2Q,
}

#[derive(Debug, Clone, Copy)]
pub enum NoiseOp<'a> {
    One(usize, &'a KrausChannel1Q),
    Two(usize, usize, &'a KrausChannel2Q),
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct NoiseModel {
    #[serde(default, deserialize_with = "one_or_many")]
    pub all_1q: Vec<KrausChannel1Q>,

    #[serde(default, deserialize_with = "one_or_many")]
    pub all_2q: Vec<KrausChannel2Q>,
    #[serde(default)]
    pub gate_noise_1q: Vec<GateNoise1Q>,
    #[serde(default)]
    pub gate_noise_2q: Vec<GateNoise2Q>,

    #[serde(default)]
    pub readout_errors: HashMap<usize, ReadoutError>,

    #[serde(default)]
    pub default_readout: Option<ReadoutError>,
}

fn one_or_many<'de, D, T>(d: D) -> Result<Vec<T>, D::Error>
where
    D: Deserializer<'de>,
    T: Deserialize<'de>,
{
    #[derive(Deserialize)]
    #[serde(untagged)]
    enum OneOrMany<T> {
        Many(Vec<T>),
        One(T),
    }
    Ok(match Option::<OneOrMany<T>>::deserialize(d)? {
        None => Vec::new(),
        Some(OneOrMany::One(x)) => vec![x],
        Some(OneOrMany::Many(v)) => v,
    })
}

impl NoiseModel {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_all_qubit_channel(&mut self, channel: KrausChannel1Q) -> &mut Self {
        self.all_1q.push(channel);
        self
    }

    pub fn add_all_qubit_channel_2q(&mut self, channel: KrausChannel2Q) -> &mut Self {
        self.all_2q.push(channel);
        self
    }

    pub fn add_all_qubit_depolarizing(&mut self, p: f64) -> &mut Self {
        self.add_all_qubit_channel(KrausChannel1Q::depolarizing(p))
    }

    pub fn add_all_qubit_depolarizing_2q(&mut self, p: f64) -> &mut Self {
        self.add_all_qubit_channel_2q(KrausChannel2Q::depolarizing_2q(p))
    }

    pub fn add_all_qubit_bit_flip(&mut self, p: f64) -> &mut Self {
        self.add_all_qubit_channel(KrausChannel1Q::bit_flip(p))
    }

    pub fn add_all_qubit_phase_flip(&mut self, p: f64) -> &mut Self {
        self.add_all_qubit_channel(KrausChannel1Q::phase_flip(p))
    }

    pub fn add_all_qubit_amplitude_damping(&mut self, gamma: f64) -> &mut Self {
        self.add_all_qubit_channel(KrausChannel1Q::amplitude_damping(gamma))
    }

    pub fn add_all_qubit_phase_damping(&mut self, lambda: f64) -> &mut Self {
        self.add_all_qubit_channel(KrausChannel1Q::phase_damping(lambda))
    }

    pub fn add_all_qubit_thermal_relaxation(&mut self, t1: f64, t2: f64, time: f64) -> &mut Self {
        self.add_all_qubit_channel(KrausChannel1Q::thermal_relaxation(t1, t2, time))
    }

    pub fn add_gate_noise(&mut self, gate: GateKind, qubit: Option<usize>, channel: KrausChannel1Q) -> &mut Self {
        self.gate_noise_1q.push(GateNoise1Q { gate, qubit, channel });
        self
    }

    pub fn add_gate_noise_2q(&mut self, gate: GateKind, qubits: Option<(usize, usize)>, channel: KrausChannel2Q) -> &mut Self {
        self.gate_noise_2q.push(GateNoise2Q { gate, qubits, channel });
        self
    }

    pub fn add_readout_error(&mut self, p0_given_1: f64, p1_given_0: f64) -> &mut Self {
        self.default_readout = Some(ReadoutError::new(p0_given_1, p1_given_0));
        self
    }

    pub fn add_qubit_readout_error(&mut self, qubit: usize, p0_given_1: f64, p1_given_0: f64) -> &mut Self {
        self.readout_errors.insert(qubit, ReadoutError::new(p0_given_1, p1_given_0));
        self
    }

    pub fn has_gate_noise(&self) -> bool {
        !(self.all_1q.is_empty() && self.all_2q.is_empty() && self.gate_noise_1q.is_empty() && self.gate_noise_2q.is_empty())
    }

    pub fn get_1q_noise(&self, kind: GateKind, qubit: usize) -> Vec<&KrausChannel1Q> {
        let exact: Vec<_> = self
            .gate_noise_1q
            .iter()
            .filter(|g| g.gate == kind && g.qubit == Some(qubit))
            .map(|g| &g.channel)
            .collect();
        if !exact.is_empty() {
            return exact;
        }
        let any: Vec<_> = self
            .gate_noise_1q
            .iter()
            .filter(|g| g.gate == kind && g.qubit.is_none())
            .map(|g| &g.channel)
            .collect();
        if !any.is_empty() {
            return any;
        }
        self.all_1q.iter().collect()
    }

    pub fn get_2q_noise(&self, kind: GateKind, q0: usize, q1: usize) -> Vec<&KrausChannel2Q> {
        let exact: Vec<_> = self
            .gate_noise_2q
            .iter()
            .filter(|g| g.gate == kind && g.qubits == Some((q0, q1)))
            .map(|g| &g.channel)
            .collect();
        if !exact.is_empty() {
            return exact;
        }
        let any: Vec<_> = self
            .gate_noise_2q
            .iter()
            .filter(|g| g.gate == kind && g.qubits.is_none())
            .map(|g| &g.channel)
            .collect();
        if !any.is_empty() {
            return any;
        }
        self.all_2q.iter().collect()
    }

    pub fn noise_after(&self, gate: &HirGate) -> Vec<NoiseOp<'_>> {
        let mut qubits: Vec<usize> = gate.controls.clone();
        qubits.extend_from_slice(&gate.targets);
        let mut ops = Vec::new();
        match qubits.len() {
            0 => {}
            1 => {
                for ch in self.get_1q_noise(gate.kind, qubits[0]) {
                    ops.push(NoiseOp::One(qubits[0], ch));
                }
            }
            2 => {
                for ch in self.get_2q_noise(gate.kind, qubits[0], qubits[1]) {
                    ops.push(NoiseOp::Two(qubits[0], qubits[1], ch));
                }
            }
            _ => {
                for &q in &qubits {
                    for ch in self.get_1q_noise(gate.kind, q) {
                        ops.push(NoiseOp::One(q, ch));
                    }
                }
            }
        }
        ops
    }

    pub fn get_readout_error(&self, qubit: usize) -> Option<ReadoutError> {
        self.readout_errors.get(&qubit).copied().or(self.default_readout)
    }

    pub fn validate(&self) -> Result<(), String> {
        let ch1 = self.all_1q.iter().chain(self.gate_noise_1q.iter().map(|g| &g.channel));
        for (i, ch) in ch1.enumerate() {
            ch.check_trace_preserving().map_err(|e| format!("1-qubit channel #{i} ({:?}): {e}", ch.kind))?;
        }
        let ch2 = self.all_2q.iter().chain(self.gate_noise_2q.iter().map(|g| &g.channel));
        for (i, ch) in ch2.enumerate() {
            ch.check_trace_preserving().map_err(|e| format!("2-qubit channel #{i} ({:?}): {e}", ch.kind))?;
        }
        Ok(())
    }

    pub fn from_json(json_str: &str) -> Result<Self, String> {
        let mut nm = serde_json::from_str::<NoiseModel>(json_str).map_err(|e| e.to_string())?;
        for ch in nm.all_1q.iter_mut().chain(nm.gate_noise_1q.iter_mut().map(|g| &mut g.channel)) {
            ch.canonicalize();
        }
        for ch in nm.all_2q.iter_mut().chain(nm.gate_noise_2q.iter_mut().map(|g| &mut g.channel)) {
            ch.canonicalize();
        }
        nm.validate()?;
        Ok(nm)
    }

    pub fn from_json_file<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        let content = std::fs::read_to_string(path.as_ref())
            .map_err(|e| format!("Failed to read noise model file '{}': {}", path.as_ref().display(), e))?;
        Self::from_json(&content)
    }
}
