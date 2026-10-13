use crate::frontend::ast::*;
use crate::frontend::diag::Diagnostic;
use serde::Deserialize;
use std::path::Path;

fn default_version() -> u32 {
    1
}

#[derive(Debug, Clone, Deserialize)]
pub struct CircuitDTO {
    #[serde(default = "default_version")]
    pub version: u32,
    pub num_qubits: u32,
    pub ops: Vec<OpDTO>,
}

#[derive(Debug, Clone, Deserialize)]
pub struct OpDTO {
    pub op: String,
    pub targets: Option<Vec<u32>>,
    pub target: Option<u32>,
    pub controls: Option<Vec<u32>>,
    pub control: Option<u32>,
    pub params: Option<Vec<f64>>,
    pub param: Option<f64>,
    pub theta: Option<f64>,
    pub angle: Option<f64>,
    pub qubit: Option<u32>,
    pub qubits: Option<Vec<u32>>,
    pub cbit: Option<u32>,
}

pub fn parse_json(input: &str) -> Result<CircuitDTO, String> {
    serde_json::from_str::<CircuitDTO>(input).map_err(|e| e.to_string())
}

pub fn parse_json_file<P: AsRef<Path>>(path: P) -> Result<CircuitDTO, String> {
    let content = std::fs::read_to_string(path.as_ref())
        .map_err(|e| format!("Failed to read file '{}': {}", path.as_ref().display(), e))?;
    parse_json(&content)
}

pub fn dto_to_ast(dto: CircuitDTO) -> Result<AstCircuit, Vec<Diagnostic>> {
    let mut diags = vec![];

    if dto.version != 1 {
        diags.push(
            Diagnostic::error(
                "E010",
                "version",
                format!("Unsupported version {}", dto.version),
            )
            .with_help("Only version 1 is supported."),
        );
    }

    let mut ops = Vec::with_capacity(dto.ops.len());
    for (i, op) in dto.ops.into_iter().enumerate() {
        let base = format!("ops[{i}]");
        let opname = op.op.to_ascii_lowercase();

        if opname == "measure" {
            let qubit = op
                .qubit
                .or(op.target)
                .or_else(|| op.targets.as_ref().and_then(|t| t.first().copied()))
                .or_else(|| op.qubits.as_ref().and_then(|q| q.first().copied()));

            let qubit = match qubit {
                Some(q) => q,
                None => {
                    diags.push(
                        Diagnostic::error(
                            "E011",
                            format!("{base}.qubit"),
                            "Missing 'qubit' for measure",
                        )
                        .with_help(r#"Example: { "op":"measure","qubit":0,"cbit":0 }"#),
                    );
                    continue;
                }
            };
            // Default cbit to qubit index if omitted
            let cbit = op.cbit.or(Some(qubit));
            ops.push(AstOp::Measure(AstMeasure { qubit, cbit }));
        } else {
            let mut targets = op.targets.unwrap_or_default();
            if targets.is_empty() {
                if let Some(t) = op.target {
                    targets.push(t);
                } else if let Some(q) = op.qubit {
                    targets.push(q);
                } else if let Some(qs) = op.qubits {
                    targets = qs;
                }
            }

            let mut controls = op.controls.unwrap_or_default();
            if controls.is_empty() {
                if let Some(c) = op.control {
                    controls.push(c);
                }
            }

            let mut params = op.params.unwrap_or_default();
            if params.is_empty() {
                if let Some(p) = op.param {
                    params.push(p);
                } else if let Some(th) = op.theta {
                    params.push(th);
                } else if let Some(ang) = op.angle {
                    params.push(ang);
                }
            }

            if targets.is_empty() {
                diags.push(Diagnostic::warning(
                    "W001",
                    format!("{base}.targets"),
                    format!("Gate '{}' has no targets", opname),
                ));
            }

            ops.push(AstOp::Gate(AstGate {
                name: opname,
                targets,
                controls,
                params,
            }));
        }
    }

    if diags
        .iter()
        .any(|d| matches!(d.severity, crate::frontend::diag::Severity::Error))
    {
        return Err(diags);
    }

    Ok(AstCircuit {
        num_qubits: dto.num_qubits,
        ops,
    })
}
