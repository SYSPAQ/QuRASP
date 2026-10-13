use num_complex::Complex;
use serde::{Deserialize, Serialize};

/// Semantic kind of 1-Qubit Quantum Noise Channel for analytical fast path dispatch
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum Channel1QKind {
    #[serde(rename = "generic")]
    Generic,
    #[serde(rename = "depolarizing")]
    Depolarizing { p: f64 },
    #[serde(rename = "bit_flip")]
    BitFlip { p: f64 },
    #[serde(rename = "phase_flip")]
    PhaseFlip { p: f64 },
    #[serde(rename = "bit_phase_flip")]
    BitPhaseFlip { p: f64 },
    #[serde(rename = "amplitude_damping")]
    AmplitudeDamping { gamma: f64 },
    #[serde(rename = "phase_damping")]
    PhaseDamping { lambda: f64 },
    #[serde(rename = "pauli")]
    Pauli { px: f64, py: f64, pz: f64 },
    #[serde(rename = "thermal_relaxation")]
    ThermalRelaxation { t1: f64, t2: f64, time: f64 },
}

impl Default for Channel1QKind {
    fn default() -> Self {
        Self::Generic
    }
}

/// Semantic kind of 2-Qubit Quantum Noise Channel for analytical fast path dispatch
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum Channel2QKind {
    #[serde(rename = "generic")]
    Generic,
    #[serde(rename = "depolarizing")]
    Depolarizing { p: f64 },
}

impl Default for Channel2QKind {
    fn default() -> Self {
        Self::Generic
    }
}

/// 1-Qubit Kraus Channel representing a CPTP map: \mathcal{E}(\rho) = \sum_k K_k \rho K_k^\dagger
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct KrausChannel1Q {
    /// Channel metadata for analytical fast path dispatch
    #[serde(default)]
    pub kind: Channel1QKind,
    /// List of 2x2 complex matrices (row-major 4-element arrays: [u00, u01, u10, u11])
    pub operators: Vec<[Complex<f64>; 4]>,
    /// Probability weights for stochastic Monte Carlo trajectory sampling (if applicable)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub probabilities: Option<Vec<f64>>,
}

/// 2-Qubit Kraus Channel representing a CPTP map: \mathcal{E}(\rho) = \sum_k K_k \rho K_k^\dagger
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct KrausChannel2Q {
    /// Channel metadata for analytical fast path dispatch
    #[serde(default)]
    pub kind: Channel2QKind,
    /// List of 4x4 complex matrices (row-major 16-element arrays)
    pub operators: Vec<[Complex<f64>; 16]>,
    /// Probability weights for stochastic Monte Carlo trajectory sampling (if applicable)
    #[serde(skip_serializing_if = "Option::is_none")]
    pub probabilities: Option<Vec<f64>>,
}

/// Classical Readout / Measurement Error Channel
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct ReadoutError {
    /// Probability of measuring 0 given true state was 1: P(0|1)
    pub p0_given_1: f64,
    /// Probability of measuring 1 given true state was 0: P(1|0)
    pub p1_given_0: f64,
}

impl ReadoutError {
    pub fn new(p0_given_1: f64, p1_given_0: f64) -> Self {
        assert!(
            (0.0..=1.0).contains(&p0_given_1) && (0.0..=1.0).contains(&p1_given_0),
            "Readout error probabilities must be in range [0, 1]"
        );
        Self {
            p0_given_1,
            p1_given_0,
        }
    }

    /// Apply measurement readout error to an ideal binary measurement outcome (0 or 1).
    pub fn apply(&self, true_bit: usize, rng_val: f64) -> usize {
        if true_bit == 0 {
            if rng_val < self.p1_given_0 { 1 } else { 0 }
        } else {
            if rng_val < self.p0_given_1 { 0 } else { 1 }
        }
    }
}

impl KrausChannel1Q {
    /// Create a custom 1-qubit Kraus channel from a list of 2x2 matrices
    pub fn custom(operators: Vec<[Complex<f64>; 4]>) -> Self {
        Self {
            kind: Channel1QKind::Generic,
            operators,
            probabilities: None,
        }
    }

    /// Single-qubit Depolarizing Channel: \mathcal{E}(\rho) = (1-p)\rho + (p/3)(X\rho X + Y\rho Y + Z\rho Z)
    pub fn depolarizing(p: f64) -> Self {
        assert!(
            (0.0..=1.0).contains(&p),
            "Depolarizing probability p must be in [0, 1]"
        );
        let k0_factor = (1.0 - p).max(0.0).sqrt();
        let p_factor = (p / 3.0).sqrt();

        let zero = Complex::new(0.0, 0.0);
        let i_comp = Complex::new(0.0, 1.0);

        // K0 = sqrt(1-p) * I
        let k0 = [
            Complex::new(k0_factor, 0.0),
            zero,
            zero,
            Complex::new(k0_factor, 0.0),
        ];

        // K1 = sqrt(p/3) * X
        let k1 = [
            zero,
            Complex::new(p_factor, 0.0),
            Complex::new(p_factor, 0.0),
            zero,
        ];

        // K2 = sqrt(p/3) * Y
        let k2 = [zero, -i_comp * p_factor, i_comp * p_factor, zero];

        // K3 = sqrt(p/3) * Z
        let k3 = [
            Complex::new(p_factor, 0.0),
            zero,
            zero,
            Complex::new(-p_factor, 0.0),
        ];

        Self {
            kind: Channel1QKind::Depolarizing { p },
            operators: vec![k0, k1, k2, k3],
            probabilities: Some(vec![1.0 - p, p / 3.0, p / 3.0, p / 3.0]),
        }
    }

    /// Bit-Flip Channel: \mathcal{E}(\rho) = (1-p)\rho + p X\rho X
    pub fn bit_flip(p: f64) -> Self {
        assert!(
            (0.0..=1.0).contains(&p),
            "Bit-flip probability p must be in [0, 1]"
        );
        let k0_factor = (1.0 - p).max(0.0).sqrt();
        let k1_factor = p.sqrt();
        let zero = Complex::new(0.0, 0.0);

        let k0 = [
            Complex::new(k0_factor, 0.0),
            zero,
            zero,
            Complex::new(k0_factor, 0.0),
        ];
        let k1 = [
            zero,
            Complex::new(k1_factor, 0.0),
            Complex::new(k1_factor, 0.0),
            zero,
        ];

        Self {
            kind: Channel1QKind::BitFlip { p },
            operators: vec![k0, k1],
            probabilities: Some(vec![1.0 - p, p]),
        }
    }

    /// Phase-Flip Channel: \mathcal{E}(\rho) = (1-p)\rho + p Z\rho Z
    pub fn phase_flip(p: f64) -> Self {
        assert!(
            (0.0..=1.0).contains(&p),
            "Phase-flip probability p must be in [0, 1]"
        );
        let k0_factor = (1.0 - p).max(0.0).sqrt();
        let k1_factor = p.sqrt();
        let zero = Complex::new(0.0, 0.0);

        let k0 = [
            Complex::new(k0_factor, 0.0),
            zero,
            zero,
            Complex::new(k0_factor, 0.0),
        ];
        let k1 = [
            Complex::new(k1_factor, 0.0),
            zero,
            zero,
            Complex::new(-k1_factor, 0.0),
        ];

        Self {
            kind: Channel1QKind::PhaseFlip { p },
            operators: vec![k0, k1],
            probabilities: Some(vec![1.0 - p, p]),
        }
    }

    /// Bit-Phase-Flip Channel: \mathcal{E}(\rho) = (1-p)\rho + p Y\rho Y
    pub fn bit_phase_flip(p: f64) -> Self {
        assert!(
            (0.0..=1.0).contains(&p),
            "Bit-phase-flip probability p must be in [0, 1]"
        );
        let k0_factor = (1.0 - p).max(0.0).sqrt();
        let k1_factor = p.sqrt();
        let zero = Complex::new(0.0, 0.0);
        let i_comp = Complex::new(0.0, 1.0);

        let k0 = [
            Complex::new(k0_factor, 0.0),
            zero,
            zero,
            Complex::new(k0_factor, 0.0),
        ];
        let k1 = [zero, -i_comp * k1_factor, i_comp * k1_factor, zero];

        Self {
            kind: Channel1QKind::BitPhaseFlip { p },
            operators: vec![k0, k1],
            probabilities: Some(vec![1.0 - p, p]),
        }
    }

    /// Amplitude Damping Channel (T1 Energy Dissipation):
    /// K0 = [[1, 0], [0, sqrt(1-gamma)]]
    /// K1 = [[0, sqrt(gamma)], [0, 0]]
    pub fn amplitude_damping(gamma: f64) -> Self {
        assert!(
            (0.0..=1.0).contains(&gamma),
            "Damping parameter gamma must be in [0, 1]"
        );
        let zero = Complex::new(0.0, 0.0);
        let one = Complex::new(1.0, 0.0);
        let k0 = [
            one,
            zero,
            zero,
            Complex::new((1.0 - gamma).max(0.0).sqrt(), 0.0),
        ];
        let k1 = [zero, Complex::new(gamma.sqrt(), 0.0), zero, zero];

        Self {
            kind: Channel1QKind::AmplitudeDamping { gamma },
            operators: vec![k0, k1],
            probabilities: None,
        }
    }

    /// Phase Damping Channel (T2 Pure Dephasing):
    /// K0 = [[1, 0], [0, sqrt(1-lambda)]]
    /// K1 = [[0, 0], [0, sqrt(lambda)]]
    pub fn phase_damping(lambda: f64) -> Self {
        assert!(
            (0.0..=1.0).contains(&lambda),
            "Phase damping parameter lambda must be in [0, 1]"
        );
        let zero = Complex::new(0.0, 0.0);
        let one = Complex::new(1.0, 0.0);
        let k0 = [
            one,
            zero,
            zero,
            Complex::new((1.0 - lambda).max(0.0).sqrt(), 0.0),
        ];
        let k1 = [zero, zero, zero, Complex::new(lambda.sqrt(), 0.0)];

        Self {
            kind: Channel1QKind::PhaseDamping { lambda },
            operators: vec![k0, k1],
            probabilities: None,
        }
    }

    /// Generalized Pauli Channel: \mathcal{E}(\rho) = (1 - px - py - pz)\rho + px X\rho X + py Y\rho Y + pz Z\rho Z
    pub fn pauli(px: f64, py: f64, pz: f64) -> Self {
        let p_identity = 1.0 - px - py - pz;
        assert!(
            p_identity >= -1e-9 && px >= 0.0 && py >= 0.0 && pz >= 0.0,
            "Sum of Pauli error probabilities must not exceed 1.0"
        );
        let zero = Complex::new(0.0, 0.0);
        let i_comp = Complex::new(0.0, 1.0);

        let k0 = [
            Complex::new(p_identity.max(0.0).sqrt(), 0.0),
            zero,
            zero,
            Complex::new(p_identity.max(0.0).sqrt(), 0.0),
        ];
        let k1 = [
            zero,
            Complex::new(px.sqrt(), 0.0),
            Complex::new(px.sqrt(), 0.0),
            zero,
        ];
        let k2 = [zero, -i_comp * py.sqrt(), i_comp * py.sqrt(), zero];
        let k3 = [
            Complex::new(pz.sqrt(), 0.0),
            zero,
            zero,
            Complex::new(-pz.sqrt(), 0.0),
        ];

        Self {
            kind: Channel1QKind::Pauli { px, py, pz },
            operators: vec![k0, k1, k2, k3],
            probabilities: Some(vec![p_identity.max(0.0), px, py, pz]),
        }
    }

    /// Thermal Relaxation Channel combining T1 energy decay and T2 dephasing over gate duration tau
    pub fn thermal_relaxation(t1: f64, t2: f64, time: f64) -> Self {
        assert!(t1 > 0.0, "T1 must be positive");
        assert!(t2 > 0.0, "T2 must be positive");
        assert!(
            t2 <= 2.0 * t1,
            "T2 must be <= 2*T1 by quantum physics bounds"
        );

        let gamma = 1.0 - (-time / t1).exp();
        let exp_t2 = (-time / t2).exp();
        let exp_t1 = (-time / t1).exp();
        let lambda = (1.0 - exp_t2.powi(2) / exp_t1).max(0.0);

        let ad = Self::amplitude_damping(gamma.clamp(0.0, 1.0));
        let pd = Self::phase_damping(lambda.clamp(0.0, 1.0));

        // Compose: PD after AD
        let mut composed_ops = Vec::new();
        for k_pd in &pd.operators {
            for k_ad in &ad.operators {
                // Matrix multiply: k_pd * k_ad
                let m = [
                    k_pd[0] * k_ad[0] + k_pd[1] * k_ad[2],
                    k_pd[0] * k_ad[1] + k_pd[1] * k_ad[3],
                    k_pd[2] * k_ad[0] + k_pd[3] * k_ad[2],
                    k_pd[2] * k_ad[1] + k_pd[3] * k_ad[3],
                ];
                composed_ops.push(m);
            }
        }

        Self {
            kind: Channel1QKind::ThermalRelaxation { t1, t2, time },
            operators: composed_ops,
            probabilities: None,
        }
    }
}

impl KrausChannel2Q {
    /// Create a custom 2-qubit Kraus channel from a list of 4x4 matrices
    pub fn custom(operators: Vec<[Complex<f64>; 16]>) -> Self {
        Self {
            kind: Channel2QKind::Generic,
            operators,
            probabilities: None,
        }
    }

    /// 2-Qubit Depolarizing Channel: \mathcal{E}(\rho) = (1-p)\rho + (p/15) \sum_{(P_i, P_j) \ne (I,I)} (P_i \otimes P_j) \rho (P_i \otimes P_j)^\dagger
    pub fn depolarizing_2q(p: f64) -> Self {
        assert!(
            (0.0..=1.0).contains(&p),
            "2-qubit depolarizing probability p must be in [0, 1]"
        );

        let pauli_1q: Vec<[Complex<f64>; 4]> = vec![
            // I
            [
                Complex::new(1.0, 0.0),
                Complex::new(0.0, 0.0),
                Complex::new(0.0, 0.0),
                Complex::new(1.0, 0.0),
            ],
            // X
            [
                Complex::new(0.0, 0.0),
                Complex::new(1.0, 0.0),
                Complex::new(1.0, 0.0),
                Complex::new(0.0, 0.0),
            ],
            // Y
            [
                Complex::new(0.0, 0.0),
                Complex::new(0.0, -1.0),
                Complex::new(0.0, 1.0),
                Complex::new(0.0, 0.0),
            ],
            // Z
            [
                Complex::new(1.0, 0.0),
                Complex::new(0.0, 0.0),
                Complex::new(0.0, 0.0),
                Complex::new(-1.0, 0.0),
            ],
        ];

        let mut ops = Vec::with_capacity(16);
        let mut probs = Vec::with_capacity(16);

        for (i, p_a) in pauli_1q.iter().enumerate() {
            for (j, p_b) in pauli_1q.iter().enumerate() {
                let factor = if i == 0 && j == 0 {
                    (1.0 - p).max(0.0).sqrt()
                } else {
                    (p / 15.0).sqrt()
                };

                let prob = if i == 0 && j == 0 { 1.0 - p } else { p / 15.0 };

                // Kronecker product: p_a (x) p_b
                let mut k16 = [Complex::new(0.0, 0.0); 16];
                for r_a in 0..2 {
                    for c_a in 0..2 {
                        for r_b in 0..2 {
                            for c_b in 0..2 {
                                let row = r_a * 2 + r_b;
                                let col = c_a * 2 + c_b;
                                k16[row * 4 + col] =
                                    p_a[r_a * 2 + c_a] * p_b[r_b * 2 + c_b] * factor;
                            }
                        }
                    }
                }
                ops.push(k16);
                probs.push(prob);
            }
        }

        Self {
            kind: Channel2QKind::Depolarizing { p },
            operators: ops,
            probabilities: Some(probs),
        }
    }
}
