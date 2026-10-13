use crate::ir::hir::GateKind;
use crate::ir::ir::{IR, IROp};

pub struct AsciiBackend;

impl crate::backends::Backend for AsciiBackend {
    fn emit(&self, ir: &IR) -> Result<String, String> {
        Ok(emit_ascii(ir))
    }
}

pub fn emit_ascii(ir: &IR) -> String {
    let nq = ir.num_qubits as usize;
    if nq == 0 {
        return "EMPTY CIRCUIT\n".to_string();
    }

    let mut cols: Vec<Vec<String>> = vec![];

    for op in &ir.ops {
        match op {
            IROp::Gate {
                kind,
                targets,
                controls,
                params,
            } => {
                cols.push(render_gate(*kind, targets, controls, params, nq));
            }
            IROp::Measure { qubit, .. } => {
                let mut col = vec!["──".to_string(); nq];
                if (*qubit as usize) < nq {
                    col[*qubit as usize] = "M ".to_string();
                }
                cols.push(col);
            }
        }
    }

    let mut lines: Vec<String> = (0..nq).map(|q| format!("q{}: ", q)).collect();
    for col in cols {
        for q in 0..nq {
            lines[q].push_str(&col[q]);
        }
    }
    lines.join("\n") + "\n"
}

fn render_gate(kind: GateKind, t: &[u32], c: &[u32], _p: &[f64], nq: usize) -> Vec<String> {
    let mut col = vec!["──".to_string(); nq];

    match kind {
        GateKind::H => {
            if !t.is_empty() && (t[0] as usize) < nq {
                col[t[0] as usize] = "H ".to_string();
            }
        }
        GateKind::X => {
            if !t.is_empty() && (t[0] as usize) < nq {
                col[t[0] as usize] = "X ".to_string();
            }
        }
        GateKind::Y => {
            if !t.is_empty() && (t[0] as usize) < nq {
                col[t[0] as usize] = "Y ".to_string();
            }
        }
        GateKind::Z => {
            if !t.is_empty() && (t[0] as usize) < nq {
                col[t[0] as usize] = "Z ".to_string();
            }
        }
        GateKind::S => {
            if !t.is_empty() && (t[0] as usize) < nq {
                col[t[0] as usize] = "S ".to_string();
            }
        }

        GateKind::T => {
            if !t.is_empty() && (t[0] as usize) < nq {
                col[t[0] as usize] = "T ".to_string();
            }
        }

        GateKind::RX => {
            if !t.is_empty() && (t[0] as usize) < nq {
                col[t[0] as usize] = "Rx".to_string();
            }
        }
        GateKind::RY => {
            if !t.is_empty() && (t[0] as usize) < nq {
                col[t[0] as usize] = "Ry".to_string();
            }
        }
        GateKind::RZ => {
            if !t.is_empty() && (t[0] as usize) < nq {
                col[t[0] as usize] = "Rz".to_string();
            }
        }
        GateKind::CX => {
            if !c.is_empty() && !t.is_empty() {
                let tt = t[0] as usize;

                if tt < nq && c.iter().all(|&q| (q as usize) < nq) {
                    // Draw all control qubits
                    for &control in c.iter() {
                        let cc = control as usize;

                        col[cc] = "■ ".to_string();
                    }

                    // Draw target
                    col[tt] = "X ".to_string();

                    // Find the lowest and highest involved qubit
                    let mut lo = tt;
                    let mut hi = tt;

                    for &control in c.iter() {
                        let cc = control as usize;
                        lo = lo.min(cc);
                        hi = hi.max(cc);
                    }

                    // Draw connecting line
                    for q in lo + 1..hi {
                        // Don't overwrite controls or target
                        if !c.contains(&(q as u32)) && q != tt {
                            col[q] = "│ ".to_string();
                        }
                    }
                }
            }
        }

        GateKind::CZ => {
            if !c.is_empty() && !t.is_empty() {
                let cc = c[0] as usize;
                let tt = t[0] as usize;
                if cc < nq && tt < nq {
                    let (lo, hi) = if cc < tt { (cc, tt) } else { (tt, cc) };
                    col[cc] = "■ ".to_string();
                    col[tt] = "Z ".to_string();
                    for q in lo + 1..hi {
                        col[q] = "│ ".to_string();
                    }
                }
            }
        }
        GateKind::SWAP => {
            if t.len() >= 2 {
                let t0 = t[0] as usize;
                let t1 = t[1] as usize;
                if t0 < nq && t1 < nq {
                    let (lo, hi) = if t0 < t1 { (t0, t1) } else { (t1, t0) };
                    col[t0] = "✕ ".to_string();
                    col[t1] = "✕ ".to_string();
                    for q in lo + 1..hi {
                        col[q] = "│ ".to_string();
                    }
                }
            }
        }
        GateKind::CSWAP => {
            if !c.is_empty() && t.len() >= 2 {
                let cc = c[0] as usize;
                let t0 = t[0] as usize;
                let t1 = t[1] as usize;
                if cc < nq && t0 < nq && t1 < nq {
                    let mut pts = vec![cc, t0, t1];
                    pts.sort_unstable();
                    let (lo, hi) = (pts[0], pts[2]);
                    col[cc] = "■ ".to_string();
                    col[t0] = "✕ ".to_string();
                    col[t1] = "✕ ".to_string();
                    for q in lo + 1..hi {
                        if col[q] == "──" {
                            col[q] = "│ ".to_string();
                        }
                    }
                }
            }
        }
        GateKind::Unitary1Q => {
            if !t.is_empty() && (t[0] as usize) < nq {
                col[t[0] as usize] = "U1".to_string();
            }
        }
        GateKind::Unitary2Q => {
            if t.len() >= 2 {
                let (t0, t1) = (t[0] as usize, t[1] as usize);
                if t0 < nq && t1 < nq {
                    let (lo, hi) = if t0 < t1 { (t0, t1) } else { (t1, t0) };
                    col[t0] = "U2".to_string();
                    col[t1] = "U2".to_string();
                    for q in lo + 1..hi {
                        if col[q] == "──" {
                            col[q] = "│ ".to_string();
                        }
                    }
                }
            }
        }
        GateKind::I => {}
    }

    for cell in col.iter_mut() {
        if cell.chars().count() == 1 {
            cell.push(' ');
        } else if cell.chars().count() > 2 {
            *cell = cell.chars().take(2).collect();
        }
    }
    col
}
