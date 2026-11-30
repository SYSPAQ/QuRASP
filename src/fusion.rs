use num_complex::Complex;

type C = Complex<f64>;

#[derive(Debug, Clone, PartialEq)]
pub struct CostModel {
    pub tenths: Vec<u32>,
}

impl CostModel {
    pub fn max_width(&self) -> usize {
        self.tenths.len()
    }

    pub fn cost(&self, w: usize) -> u64 {
        if (1..=self.max_width()).contains(&w) { self.tenths[w - 1] as u64 } else { u64::MAX }
    }
}

pub struct OpInfo {
    pub qubits: Vec<usize>,

    pub u: Option<Vec<C>>,

    pub cost: u64,
}

#[derive(Debug, Clone)]
pub enum Fused<T> {
    Op(T),

    Block { qubits: Vec<usize>, u: Vec<C> },
}

struct Block<T> {
    qubits: Vec<usize>,
    u: Vec<C>,

    ops: Vec<T>,

    lone_cost: u64,
}

pub fn fuse<T: Clone>(ops: &[T], model: &CostModel, strict: bool, info: impl Fn(&T) -> OpInfo) -> Vec<Fused<T>> {
    let max_width = model.max_width();
    let mut out = Vec::with_capacity(ops.len());
    let mut open: Vec<Block<T>> = Vec::new();
    for op in ops {
        let OpInfo { qubits, u, cost } = info(op);
        let hit: Vec<usize> = (0..open.len()).filter(|&b| open[b].qubits.iter().any(|q| qubits.contains(q))).collect();
        let Some(u) = u else {
            for &b in hit.iter().rev() {
                emit(open.remove(b), &mut out);
            }
            out.push(Fused::Op(op.clone()));
            continue;
        };
        let mut union = qubits.clone();
        for &b in &hit {
            for &q in &open[b].qubits {
                if !union.contains(&q) {
                    union.push(q);
                }
            }
        }
        let separate: u64 = hit.iter().map(|&b| block_cost(&open[b], model)).sum::<u64>() + cost;
        let merged_cost = model.cost(union.len());
        if union.len() <= max_width && (merged_cost < separate || (!strict && merged_cost == separate)) {
            let mut merged = Block { qubits: union.clone(), u: identity(union.len()), ops: Vec::new(), lone_cost: 0 };
            for &b in hit.iter().rev() {
                let blk = open.remove(b);
                merged.u = matmul(&embed(&blk.u, &blk.qubits, &union), &merged.u);
                merged.lone_cost = blk.lone_cost;
                merged.ops.splice(0..0, blk.ops);
            }
            merged.u = matmul(&embed(&u, &qubits, &union), &merged.u);
            if merged.ops.is_empty() {
                merged.lone_cost = cost;
            }
            merged.ops.push(op.clone());
            open.push(merged);
        } else {
            for &b in hit.iter().rev() {
                emit(open.remove(b), &mut out);
            }
            if qubits.len() <= max_width {
                open.push(Block { qubits, u, ops: vec![op.clone()], lone_cost: cost });
            } else {
                out.push(Fused::Op(op.clone()));
            }
        }
    }
    for blk in open {
        emit(blk, &mut out);
    }
    out
}

fn block_cost<T>(b: &Block<T>, model: &CostModel) -> u64 {
    if b.ops.len() == 1 { b.lone_cost } else { model.cost(b.qubits.len()) }
}

fn emit<T>(b: Block<T>, out: &mut Vec<Fused<T>>) {
    if b.ops.len() == 1 {
        out.extend(b.ops.into_iter().map(Fused::Op));
    } else {
        out.push(Fused::Block { qubits: b.qubits, u: b.u });
    }
}

pub fn controlled_dense(targets: &[usize], controls: &[usize], u: &[C]) -> (Vec<usize>, Vec<C>) {
    let t = targets.len();
    let mut qubits = targets.to_vec();
    qubits.extend_from_slice(controls);
    let w = qubits.len();
    let (dim, tdim) = (1usize << w, 1usize << t);
    let ctrl_bits = (dim - 1) & !(tdim - 1);
    let mut m = vec![C::new(0.0, 0.0); dim * dim];
    for r in 0..dim {
        for c in 0..dim {
            if r & ctrl_bits != c & ctrl_bits {
                continue;
            }
            m[r * dim + c] = if r & ctrl_bits == ctrl_bits {
                u[(r & (tdim - 1)) * tdim + (c & (tdim - 1))]
            } else if r == c {
                C::new(1.0, 0.0)
            } else {
                C::new(0.0, 0.0)
            };
        }
    }
    (qubits, m)
}

fn identity(w: usize) -> Vec<C> {
    let dim = 1 << w;
    let mut m = vec![C::new(0.0, 0.0); dim * dim];
    for i in 0..dim {
        m[i * dim + i] = C::new(1.0, 0.0);
    }
    m
}

pub fn embed(a: &[C], sub: &[usize], full: &[usize]) -> Vec<C> {
    let (m, w) = (sub.len(), full.len());
    let (sdim, dim) = (1usize << m, 1usize << w);
    let pos: Vec<usize> = sub.iter().map(|q| full.iter().position(|f| f == q).unwrap()).collect();
    let sub_mask: usize = pos.iter().map(|p| 1 << p).sum();
    let pick = |x: usize| pos.iter().enumerate().fold(0, |acc, (i, &p)| acc | ((x >> p & 1) << i));
    let mut out = vec![C::new(0.0, 0.0); dim * dim];
    for r in 0..dim {
        for c in 0..dim {
            if r & !sub_mask == c & !sub_mask {
                out[r * dim + c] = a[pick(r) * sdim + pick(c)];
            }
        }
    }
    out
}

pub fn matmul(a: &[C], b: &[C]) -> Vec<C> {
    let dim = (a.len() as f64).sqrt() as usize;
    let mut out = vec![C::new(0.0, 0.0); dim * dim];
    for i in 0..dim {
        for k in 0..dim {
            let x = a[i * dim + k];
            if x == C::new(0.0, 0.0) {
                continue;
            }
            for j in 0..dim {
                out[i * dim + j] += x * b[k * dim + j];
            }
        }
    }
    out
}
