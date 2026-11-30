use qurasp::QuantumCircuit;

fn main() {
    println!("=== 2-Qubit Bell State Preparation ===");
    let mut qc = QuantumCircuit::new(2);
    qc.h(0).cx(0, 1);

    qc.draw();

    let res = qc.simulate(1000);
    println!("{}", res.to_display_string());
}
