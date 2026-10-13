use crate::density_matrix::density_matrix::DensityMatrix;
use crate::representation::index_to_bin;
use rand::Rng;
use std::io;

pub fn measure(dm: &DensityMatrix) -> usize {
    let n = dm.n;
    let size = 1usize << n;

    let r: f64 = rand::thread_rng().r#gen();
    let mut cumulative = 0.0;

    for i in 0..size {
        let probability = dm.data[i * size + i].re;

        cumulative += probability;

        if r < cumulative {
            return i;
        }
    }

    size - 1
}

pub fn sample_counts(dm: &DensityMatrix, shots: usize) -> Vec<usize> {
    let n = dm.n;
    let size = 1 << n;

    let mut counts = vec![0usize; size];

    for _ in 0..shots {
        let res = measure(dm);
        counts[res] += 1;
    }

    counts
}
pub fn measure_all_dm(dm: &DensityMatrix) {
    let n = dm.n;

    let mut input = String::new();
    println!("Enter number of shots:");
    io::stdin().read_line(&mut input).unwrap();
    let shots: usize = input.trim().parse().unwrap_or(1024);

    let counts = sample_counts(dm, shots);
    let size = 1 << n;

    println!("{{");
    for i in 0..size {
        if counts[i] > 0 {
            let state = index_to_bin(i, n);
            println!("  \"{}\": {},", state, counts[i]);
        }
    }
    println!("}}");
}
