use crate::ir::hir::GateKind;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct IR {
    pub num_qubits: u32,
    pub num_cbits: u32,
    pub ops: Vec<IROp>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum IROp {
    Gate {
        kind: GateKind,
        targets: Vec<u32>,
        controls: Vec<u32>,
        params: Vec<f64>,
    },
    Measure {
        qubit: u32,
        cbit: u32,
    },
}

impl IR {
    pub fn gate(kind: GateKind, targets: Vec<u32>, controls: Vec<u32>, params: Vec<f64>) -> IROp {
        IROp::Gate {
            kind,
            targets,
            controls,
            params,
        }
    }
}
