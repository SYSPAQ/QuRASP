use crate::frontend::ast::*;
use crate::frontend::diag::{Diagnostic, Severity};
use crate::ir::gates::gate_kind_and_sig;
use crate::ir::hir::*;
use std::collections::HashSet;

pub fn validate_ast(ast: AstCircuit) -> Result<HirCircuit, Vec<Diagnostic>> {
    let mut diags = vec![];
    let nq = ast.num_qubits;

    // Determine num_cbits = 1 + max(cbit), require cbit for measure.
    let mut max_cbit: Option<u32> = None;
    for (i, op) in ast.ops.iter().enumerate() {
        if let AstOp::Measure(m) = op {
            if let Some(c) = m.cbit {
                max_cbit = Some(max_cbit.map(|x| x.max(c)).unwrap_or(c));
            } else {
                diags.push(
                    Diagnostic::error("E009", format!("ops[{i}].cbit"), "Missing cbit for measure")
                        .with_help(r#"Example: { "op":"measure","qubit":0,"cbit":0 }"#),
                );
            }
        }
    }
    if diags.iter().any(|d| matches!(d.severity, Severity::Error)) {
        return Err(diags);
    }
    let num_cbits = max_cbit.map(|m| m + 1).unwrap_or(0);

    let mut ops = Vec::with_capacity(ast.ops.len());
    for (i, op) in ast.ops.into_iter().enumerate() {
        match op {
            AstOp::Gate(g) => {
                let base = format!("ops[{i}]");

                let (kind, sig) = match gate_kind_and_sig(&g.name) {
                    Some(x) => x,
                    None => {
                        diags.push(
                            Diagnostic::error("E001", format!("{base}.op"), format!("Unknown gate '{}'", g.name))
                                .with_help("Supported gates: h, x, y, z, s, t, cx, cz, swap, cswap, rx, ry, rz, i"),
                        );
                        continue;
                    }
                };

                if g.targets.len() != sig.targets {
                    diags.push(Diagnostic::error(
                        "E002",
                        format!("{base}.targets"),
                        format!(
                            "Gate '{}' expects {} target(s), found {}",
                            g.name,
                            sig.targets,
                            g.targets.len()
                        ),
                    ));
                    continue;
                }
                if g.controls.len() != sig.controls {
                    diags.push(Diagnostic::error(
                        "E003",
                        format!("{base}.controls"),
                        format!(
                            "Gate '{}' expects {} control(s), found {}",
                            g.name,
                            sig.controls,
                            g.controls.len()
                        ),
                    ));
                    continue;
                }
                if !(sig.params_min..=sig.params_max).contains(&g.params.len()) {
                    diags.push(
                        Diagnostic::error(
                            "E004",
                            format!("{base}.params"),
                            format!(
                                "Gate '{}' expects params in range [{}..{}], found {}",
                                g.name,
                                sig.params_min,
                                sig.params_max,
                                g.params.len()
                            ),
                        )
                        .with_help(r#"Example: { "op":"rz","targets":[0],"params":[1.5708] }"#),
                    );
                    continue;
                }

                // Target bounds
                for (j, &t) in g.targets.iter().enumerate() {
                    if t >= nq {
                        diags.push(
                            Diagnostic::error(
                                "E005",
                                format!("{base}.targets[{j}]"),
                                "Qubit index out of range",
                            )
                            .with_help(format!("Valid qubit range is 0..{}", nq.saturating_sub(1))),
                        );
                    }
                }

                // Control bounds
                for (j, &c) in g.controls.iter().enumerate() {
                    if c >= nq {
                        diags.push(
                            Diagnostic::error(
                                "E006",
                                format!("{base}.controls[{j}]"),
                                "Qubit index out of range",
                            )
                            .with_help(format!("Valid qubit range is 0..{}", nq.saturating_sub(1))),
                        );
                    }
                }

                // Duplicate targets check (e.g. swap on [0, 0])
                let mut target_set = HashSet::new();
                for &t in &g.targets {
                    if !target_set.insert(t) {
                        diags.push(
                            Diagnostic::error(
                                "E013",
                                format!("{base}.targets"),
                                "Duplicate target qubits specified",
                            )
                            .with_help("Target qubits must be distinct."),
                        );
                    }
                }

                // Duplicate controls check (e.g. ccx on controls [0, 0])
                let mut control_set = HashSet::new();
                for &c in &g.controls {
                    if !control_set.insert(c) {
                        diags.push(
                            Diagnostic::error(
                                "E014",
                                format!("{base}.controls"),
                                "Duplicate control qubits specified",
                            )
                            .with_help("Control qubits must be distinct."),
                        );
                    }
                }

                // Control/target overlap
                for &c in &g.controls {
                    if target_set.contains(&c) {
                        diags.push(
                            Diagnostic::error(
                                "E007",
                                base.clone(),
                                "Control/target overlap not allowed",
                            )
                            .with_help("A qubit cannot be both control and target in the same op."),
                        );
                    }
                }

                if diags
                    .iter()
                    .any(|d| matches!(d.severity, Severity::Error) && d.path.starts_with(&base))
                {
                    continue;
                }

                ops.push(HirOp::Gate(HirGate {
                    kind,
                    targets: g.targets.into_iter().map(|x| x as usize).collect(),
                    controls: g.controls.into_iter().map(|x| x as usize).collect(),
                    params: g.params,
                }));
            }

            AstOp::Measure(m) => {
                let base = format!("ops[{i}]");

                if m.qubit >= nq {
                    diags.push(
                        Diagnostic::error(
                            "E008",
                            format!("{base}.qubit"),
                            "Qubit index out of range",
                        )
                        .with_help(format!("Valid qubit range is 0..{}", nq.saturating_sub(1))),
                    );
                    continue;
                }
                let cbit = m.cbit.expect("checked earlier");
                if cbit >= num_cbits {
                    diags.push(
                        Diagnostic::error(
                            "E012",
                            format!("{base}.cbit"),
                            "Classical bit index out of range",
                        )
                        .with_help(format!(
                            "Valid cbit range is 0..{}",
                            num_cbits.saturating_sub(1)
                        )),
                    );
                    continue;
                }

                ops.push(HirOp::Measure(HirMeasure {
                    qubit: m.qubit,
                    cbit,
                }));
            }
        }
    }

    if diags.iter().any(|d| matches!(d.severity, Severity::Error)) {
        return Err(diags);
    }

    Ok(HirCircuit {
        num_qubits: nq,
        num_cbits,
        ops,
    })
}
