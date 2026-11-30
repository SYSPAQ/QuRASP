use num_complex::Complex;
use serde::Serialize;
use std::f64::consts::PI;
use std::fmt;

#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub struct BlochVector {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

impl BlochVector {
    pub fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    pub fn from_rho(rho00: f64, rho11: f64, rho01: Complex<f64>) -> Self {
        let clean = |v: f64| if v.abs() < 1e-14 { 0.0 } else { v };
        Self { x: clean(2.0 * rho01.re), y: clean(-2.0 * rho01.im), z: clean(rho00 - rho11) }
    }

    pub fn length(&self) -> f64 {
        (self.x * self.x + self.y * self.y + self.z * self.z).sqrt()
    }

    pub fn theta(&self) -> f64 {
        let r = self.length();
        if r < 1e-12 { 0.0 } else { (self.z / r).clamp(-1.0, 1.0).acos() }
    }

    pub fn phi(&self) -> f64 {
        if self.x.hypot(self.y) < 1e-12 {
            0.0
        } else {
            self.y.atan2(self.x).rem_euclid(2.0 * PI) + 0.0
        }
    }

    pub fn purity(&self) -> f64 {
        (1.0 + self.length().powi(2)) / 2.0
    }
}

impl fmt::Display for BlochVector {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let clean = |v: f64| if v.abs() < 5e-7 { 0.0 } else { v };
        write!(
            f,
            "x={:+.4} y={:+.4} z={:+.4}  |r|={:.4}  theta={:.1} deg  phi={:.1} deg",
            clean(self.x),
            clean(self.y),
            clean(self.z),
            self.length(),
            self.theta().to_degrees(),
            self.phi().to_degrees()
        )
    }
}

pub fn bloch_table(vectors: &[BlochVector]) -> String {
    let mut out = String::from("Bloch vectors (each qubit on its own; |r| < 1 means mixed or entangled):\n");
    for (q, v) in vectors.iter().enumerate() {
        out.push_str(&format!("  q{q}: {v}\n"));
    }
    out
}

const CELL_W: f64 = 200.0;
const CELL_H: f64 = 245.0;
const RADIUS: f64 = 70.0;
const PER_ROW: usize = 6;

fn project(p: [f64; 3]) -> (f64, f64, f64) {
    let (az, el) = (30f64.to_radians(), 20f64.to_radians());
    let right = [-az.sin(), az.cos(), 0.0];
    let up = [-el.sin() * az.cos(), -el.sin() * az.sin(), el.cos()];
    let toward = [el.cos() * az.cos(), el.cos() * az.sin(), el.sin()];
    let dot = |a: [f64; 3]| a[0] * p[0] + a[1] * p[1] + a[2] * p[2];
    (dot(right) * RADIUS, -dot(up) * RADIUS, dot(toward))
}

fn great_circle(cx: f64, cy: f64, f: impl Fn(f64) -> [f64; 3]) -> (String, String) {
    let (mut front, mut back) = (String::new(), String::new());
    let steps = 96;
    for i in 0..steps {
        let (t0, t1) = (2.0 * PI * i as f64 / steps as f64, 2.0 * PI * (i + 1) as f64 / steps as f64);
        let (a, b) = (project(f(t0)), project(f(t1)));
        let seg = format!("M{:.1},{:.1}L{:.1},{:.1}", cx + a.0, cy + a.1, cx + b.0, cy + b.1);
        if a.2 + b.2 >= 0.0 { front.push_str(&seg) } else { back.push_str(&seg) }
    }
    (front, back)
}

pub fn bloch_svg(vectors: &[BlochVector], title: Option<&str>) -> String {
    let n = vectors.len().max(1);
    let cols = n.min(PER_ROW);
    let rows = n.div_ceil(PER_ROW);
    let top = if title.is_some() { 30.0 } else { 0.0 };
    let (w, h) = (cols as f64 * CELL_W, rows as f64 * CELL_H + top);
    let mut s = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{w}\" height=\"{h}\" viewBox=\"0 0 {w} {h}\" \
         font-family=\"Helvetica, Arial, sans-serif\">\n\
         <rect width=\"{w}\" height=\"{h}\" fill=\"#ffffff\"/>\n"
    );
    if let Some(t) = title {
        s.push_str(&format!(
            "<text x=\"{:.1}\" y=\"20\" font-size=\"15\" text-anchor=\"middle\" fill=\"#222\">{}</text>\n",
            w / 2.0,
            escape(t)
        ));
    }
    for (q, v) in vectors.iter().enumerate() {
        let cx = (q % PER_ROW) as f64 * CELL_W + CELL_W / 2.0;
        let cy = (q / PER_ROW) as f64 * CELL_H + top + 100.0;
        s.push_str(&sphere(cx, cy, q, v));
    }
    s.push_str("</svg>\n");
    s
}

fn sphere(cx: f64, cy: f64, q: usize, v: &BlochVector) -> String {
    let mut s = String::new();
    let grey = "#9a9a9a";

    s.push_str(&format!(
        "<circle cx=\"{cx:.1}\" cy=\"{cy:.1}\" r=\"{RADIUS}\" fill=\"#f4f6fa\" stroke=\"#555\" stroke-width=\"1.2\"/>\n"
    ));
    for f in [
        (|t: f64| [t.cos(), t.sin(), 0.0]) as fn(f64) -> [f64; 3],
        |t: f64| [t.cos(), 0.0, t.sin()],
    ] {
        let (front, back) = great_circle(cx, cy, f);
        s.push_str(&format!("<path d=\"{back}\" stroke=\"{grey}\" stroke-width=\"0.8\" stroke-dasharray=\"3 3\" fill=\"none\"/>\n"));
        s.push_str(&format!("<path d=\"{front}\" stroke=\"{grey}\" stroke-width=\"0.9\" fill=\"none\"/>\n"));
    }

    for (dir, label, anchor) in [
        ([0.0, 0.0, 1.0], "|0\u{27E9}", "middle"),
        ([0.0, 0.0, -1.0], "|1\u{27E9}", "middle"),
        ([1.0, 0.0, 0.0], "x", "end"),
        ([0.0, 1.0, 0.0], "y", "start"),
    ] {
        let a = project(dir);
        let (lx, ly) = (cx + a.0 * 1.18, cy + a.1 * 1.18 + 4.0);
        s.push_str(&format!(
            "<line x1=\"{cx:.1}\" y1=\"{cy:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{grey}\" stroke-width=\"0.8\"/>\n",
            cx + a.0,
            cy + a.1
        ));
        let dy = if dir[2] > 0.0 { -4.0 } else if dir[2] < 0.0 { 8.0 } else { 0.0 };
        s.push_str(&format!(
            "<text x=\"{lx:.1}\" y=\"{:.1}\" font-size=\"12\" text-anchor=\"{anchor}\" fill=\"#333\">{label}</text>\n",
            ly + dy
        ));
    }

    let tip = project([v.x, v.y, v.z]);
    let foot = project([v.x, v.y, 0.0]);
    let color = "#c0392b";
    if v.z.abs() > 1e-6 && v.x.hypot(v.y) > 1e-6 {
        s.push_str(&format!(
            "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{color}\" stroke-width=\"0.8\" stroke-dasharray=\"2 2\"/>\n",
            cx + tip.0, cy + tip.1, cx + foot.0, cy + foot.1
        ));
    }
    if v.length() > 1e-6 {
        s.push_str(&format!(
            "<line x1=\"{cx:.1}\" y1=\"{cy:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{color}\" stroke-width=\"2.4\" stroke-linecap=\"round\"/>\n",
            cx + tip.0, cy + tip.1
        ));
    }
    s.push_str(&format!(
        "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"4.5\" fill=\"{color}\"/>\n",
        cx + tip.0,
        cy + tip.1
    ));

    let clean = |x: f64| if x.abs() < 5e-4 { 0.0 } else { x };
    s.push_str(&format!(
        "<text x=\"{cx:.1}\" y=\"{:.1}\" font-size=\"13\" text-anchor=\"middle\" fill=\"#222\" font-weight=\"bold\">q{q}</text>\n",
        cy + RADIUS + 42.0
    ));
    s.push_str(&format!(
        "<text x=\"{cx:.1}\" y=\"{:.1}\" font-size=\"11\" text-anchor=\"middle\" fill=\"#444\">({:.2}, {:.2}, {:.2})  |r| = {:.2}</text>\n",
        cy + RADIUS + 58.0,
        clean(v.x), clean(v.y), clean(v.z), v.length()
    ));
    s
}

fn escape(t: &str) -> String {
    t.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

pub fn show_svg_in_notebook(svg: &str) {
    println!("EVCXR_BEGIN_CONTENT image/svg+xml\n{svg}\nEVCXR_END_CONTENT");
}
