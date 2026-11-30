use qurasp::{NoiseModel, QuantumCircuit};

fn main() {
    let mut qc = QuantumCircuit::new(6);
    qc.h(1);
    qc.h(2).s(2);
    qc.ry(3, 2.0).rz(3, 0.8);
    qc.h(4).cx(4, 5);
    let pure = qc.bloch_vectors();
    print!("{}", qurasp::representation::bloch::bloch_table(&pure));

    let mut nm = NoiseModel::new();
    nm.add_all_qubit_depolarizing(0.05).add_all_qubit_amplitude_damping(0.1);
    let noisy = qc.simulate_dm_noisy(&nm, None).bloch_vectors();
    print!("\nWith noise:\n{}", qurasp::representation::bloch::bloch_table(&noisy));

    let svg = qurasp::representation::bloch::bloch_svg(&pure, Some("Ideal"));
    std::fs::write("bloch_demo.svg", &svg).unwrap();
    let svg = qurasp::representation::bloch::bloch_svg(&noisy, Some("With depolarizing and amplitude-damping noise"));
    std::fs::write("bloch_demo_noisy.svg", &svg).unwrap();
    println!("\nwrote bloch_demo.svg and bloch_demo_noisy.svg");
}
