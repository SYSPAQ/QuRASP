use crate::ir::hir::GateKind;

#[derive(Debug, Clone, Copy)]
pub struct GateSig {
    pub targets: usize,
    pub controls: usize,
    pub params_min: usize,
    pub params_max: usize,
}

pub fn gate_kind_and_sig(name: &str) -> Option<(GateKind, GateSig)> {
    let n = name.to_ascii_lowercase();
    let (k, sig) = match n.as_str() {
        "h" => (
            GateKind::H,
            GateSig {
                targets: 1,
                controls: 0,
                params_min: 0,
                params_max: 0,
            },
        ),
        "x" => (
            GateKind::X,
            GateSig {
                targets: 1,
                controls: 0,
                params_min: 0,
                params_max: 0,
            },
        ),
        "y" => (
            GateKind::Y,
            GateSig {
                targets: 1,
                controls: 0,
                params_min: 0,
                params_max: 0,
            },
        ),
        "z" => (
            GateKind::Z,
            GateSig {
                targets: 1,
                controls: 0,
                params_min: 0,
                params_max: 0,
            },
        ),
        "s" => (
            GateKind::S,
            GateSig {
                targets: 1,
                controls: 0,
                params_min: 0,
                params_max: 0,
            },
        ),
        "t" => (
            GateKind::T,
            GateSig {
                targets: 1,
                controls: 0,
                params_min: 0,
                params_max: 0,
            },
        ),
        "cx" | "cnot" => (
            GateKind::CX,
            GateSig {
                targets: 1,
                controls: 1,
                params_min: 0,
                params_max: 0,
            },
        ),
        "cz" => (
            GateKind::CZ,
            GateSig {
                targets: 1,
                controls: 1,
                params_min: 0,
                params_max: 0,
            },
        ),
        "swap" => (
            GateKind::SWAP,
            GateSig {
                targets: 2,
                controls: 0,
                params_min: 0,
                params_max: 0,
            },
        ),
        "cswap" | "fredkin" => (
            GateKind::CSWAP,
            GateSig {
                targets: 2,
                controls: 1,
                params_min: 0,
                params_max: 0,
            },
        ),
        "rx" => (
            GateKind::RX,
            GateSig {
                targets: 1,
                controls: 0,
                params_min: 1,
                params_max: 1,
            },
        ),
        "ry" => (
            GateKind::RY,
            GateSig {
                targets: 1,
                controls: 0,
                params_min: 1,
                params_max: 1,
            },
        ),
        "rz" => (
            GateKind::RZ,
            GateSig {
                targets: 1,
                controls: 0,
                params_min: 1,
                params_max: 1,
            },
        ),
        "i" | "id" | "identity" => (
            GateKind::I,
            GateSig {
                targets: 1,
                controls: 0,
                params_min: 0,
                params_max: 0,
            },
        ),
        _ => return None,
    };
    Some((k, sig))
}
