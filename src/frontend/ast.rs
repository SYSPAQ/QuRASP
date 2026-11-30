#[derive(Debug, Clone)]
pub struct AstCircuit {
    pub num_qubits: u32,
    pub ops: Vec<AstOp>,
}

#[derive(Debug, Clone)]
pub enum AstOp {
    Gate(AstGate),
    Measure(AstMeasure),
}

#[derive(Debug, Clone)]
pub struct AstGate {
    pub name: String,
    pub targets: Vec<u32>,
    pub controls: Vec<u32>,
    pub params: Vec<f64>,
}

#[derive(Debug, Clone)]
pub struct AstMeasure {
    pub qubit: u32,
    pub cbit: Option<u32>,
}
