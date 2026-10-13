use num_complex::Complex64;

#[derive(Debug, Clone)]
pub struct MPSTensor {
    pub left_dim: usize,
    pub physical_dim: usize,
    pub right_dim: usize,
    pub data: Vec<Complex64>,
}

impl MPSTensor {
    pub fn zeros(
        left_dim: usize,
        physical_dim: usize,
        right_dim: usize,
    ) -> Self {
        assert!(left_dim > 0);
        assert!(physical_dim > 0);
        assert!(right_dim > 0);

        Self {
            left_dim,
            physical_dim,
            right_dim,
            data: vec![
                Complex64::new(0.0, 0.0);
                left_dim * physical_dim * right_dim
            ],
        }
    }

    fn offset(&self, l: usize, s: usize, r: usize) -> usize {
        assert!(l < self.left_dim);
        assert!(s < self.physical_dim);
        assert!(r < self.right_dim);

        (l * self.physical_dim + s) * self.right_dim + r
    }

    pub fn get(&self, l: usize, s: usize, r: usize) -> Complex64 {
        self.data[self.offset(l, s, r)]
    }

    pub fn set(
        &mut self,
        l: usize,
        s: usize,
        r: usize,
        value: Complex64,
    ) {
        let i = self.offset(l, s, r);
        self.data[i] = value;
    }
    pub fn zero_state() -> Self {
        let mut tensor = Self::zeros(1, 2, 1);

        tensor.set(0, 0, 0, Complex64::new(1.0, 0.0));
        tensor.set(0, 1, 0, Complex64::new(0.0, 0.0));

        tensor
    }
}
pub struct MPS{
    pub tensors:Vec<MPSTensor>,
    pub num_qubits:usize,
    pub max_dim:Option<usize>,
    pub truncation_tolerance:f64
}
impl MPS {
    /// Initialises an n-qubit MPS in the state |00...0>.
    ///
    /// Tensor index 0 corresponds to qubit 0 (LSB convention).
    pub fn new(num_qubits: usize) -> Self {
        assert!(num_qubits > 0, "MPS must contain at least one qubit");

        let tensors = (0..num_qubits)
            .map(|_| MPSTensor::zero_state())
            .collect();

        Self {
            tensors,
            num_qubits,
            max_dim: None,
            truncation_tolerance: 1e-12,
        }
    }
}