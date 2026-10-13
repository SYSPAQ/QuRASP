use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::path::Path;

use crate::ir::hir::GateKind;
use crate::noise::channel::{KrausChannel1Q, KrausChannel2Q, ReadoutError};

/// A comprehensive Quantum Noise Model defining gate-level and measurement noise.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct NoiseModel {
    /// Default 1-qubit noise channel applied after every single-qubit gate
    pub all_1q: Option<KrausChannel1Q>,
    /// Default 2-qubit noise channel applied after every 2-qubit entangling gate
    pub all_2q: Option<KrausChannel2Q>,
    /// Gate-specific / Qubit-specific 1-qubit noise mappings: (GateKind, Option<qubit>) -> KrausChannel1Q
    #[serde(skip)]
    pub gate_noise_1q: HashMap<(GateKind, Option<usize>), KrausChannel1Q>,
    /// Specific readout error per qubit index
    #[serde(default)]
    pub readout_errors: HashMap<usize, ReadoutError>,
    /// Default readout error applied to all measurements if qubit-specific error is not defined
    pub default_readout: Option<ReadoutError>,
}

impl NoiseModel {
    /// Create a new, noiseless noise model
    pub fn new() -> Self {
        Self::default()
    }

    /// Add uniform depolarizing noise to all 1-qubit gates
    pub fn add_all_qubit_depolarizing(&mut self, p: f64) -> &mut Self {
        self.all_1q = Some(KrausChannel1Q::depolarizing(p));
        self
    }

    /// Add uniform 2-qubit depolarizing noise to all 2-qubit gates (CX, CZ, SWAP, etc.)
    pub fn add_all_qubit_depolarizing_2q(&mut self, p: f64) -> &mut Self {
        self.all_2q = Some(KrausChannel2Q::depolarizing_2q(p));
        self
    }

    /// Add uniform bit-flip noise to all 1-qubit gates
    pub fn add_all_qubit_bit_flip(&mut self, p: f64) -> &mut Self {
        self.all_1q = Some(KrausChannel1Q::bit_flip(p));
        self
    }

    /// Add uniform phase-flip noise to all 1-qubit gates
    pub fn add_all_qubit_phase_flip(&mut self, p: f64) -> &mut Self {
        self.all_1q = Some(KrausChannel1Q::phase_flip(p));
        self
    }

    /// Add amplitude damping (T1 relaxation) to all 1-qubit gates
    pub fn add_all_qubit_amplitude_damping(&mut self, gamma: f64) -> &mut Self {
        self.all_1q = Some(KrausChannel1Q::amplitude_damping(gamma));
        self
    }

    /// Add phase damping (T2 pure dephasing) to all 1-qubit gates
    pub fn add_all_qubit_phase_damping(&mut self, lambda: f64) -> &mut Self {
        self.all_1q = Some(KrausChannel1Q::phase_damping(lambda));
        self
    }

    /// Add thermal relaxation noise (T1, T2, time) to all 1-qubit gates
    pub fn add_all_qubit_thermal_relaxation(&mut self, t1: f64, t2: f64, time: f64) -> &mut Self {
        self.all_1q = Some(KrausChannel1Q::thermal_relaxation(t1, t2, time));
        self
    }

    /// Attach a custom 1-qubit Kraus channel to a specific gate kind and optional target qubit
    pub fn add_gate_noise(
        &mut self,
        gate: GateKind,
        qubit: Option<usize>,
        channel: KrausChannel1Q,
    ) -> &mut Self {
        self.gate_noise_1q.insert((gate, qubit), channel);
        self
    }

    /// Add global readout error for all measurement operations
    pub fn add_readout_error(&mut self, p0_given_1: f64, p1_given_0: f64) -> &mut Self {
        self.default_readout = Some(ReadoutError::new(p0_given_1, p1_given_0));
        self
    }

    /// Add qubit-specific readout error for measurements on a particular qubit
    pub fn add_qubit_readout_error(
        &mut self,
        qubit: usize,
        p0_given_1: f64,
        p1_given_0: f64,
    ) -> &mut Self {
        self.readout_errors
            .insert(qubit, ReadoutError::new(p0_given_1, p1_given_0));
        self
    }

    /// Retrieve the applicable 1-qubit noise channel for a given gate and target qubit
    pub fn get_1q_noise(&self, kind: GateKind, qubit: usize) -> Option<&KrausChannel1Q> {
        // 1. Check exact (Gate, Some(qubit))
        if let Some(ch) = self.gate_noise_1q.get(&(kind, Some(qubit))) {
            return Some(ch);
        }
        // 2. Check (Gate, None)
        if let Some(ch) = self.gate_noise_1q.get(&(kind, None)) {
            return Some(ch);
        }
        // 3. Fallback to default all_1q
        self.all_1q.as_ref()
    }

    /// Retrieve the applicable 2-qubit noise channel for a given gate and targets
    pub fn get_2q_noise(&self, _kind: GateKind, _q0: usize, _q1: usize) -> Option<&KrausChannel2Q> {
        self.all_2q.as_ref()
    }

    /// Retrieve the readout error for a given qubit
    pub fn get_readout_error(&self, qubit: usize) -> Option<ReadoutError> {
        self.readout_errors
            .get(&qubit)
            .copied()
            .or(self.default_readout)
    }

    /// Parse a NoiseModel from JSON
    pub fn from_json(json_str: &str) -> Result<Self, String> {
        serde_json::from_str::<NoiseModel>(json_str).map_err(|e| e.to_string())
    }

    /// Load a NoiseModel from a JSON file
    pub fn from_json_file<P: AsRef<Path>>(path: P) -> Result<Self, String> {
        let content = std::fs::read_to_string(path.as_ref()).map_err(|e| {
            format!(
                "Failed to read noise model file '{}': {}",
                path.as_ref().display(),
                e
            )
        })?;
        Self::from_json(&content)
    }
}
