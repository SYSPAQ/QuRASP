use qurasp::QuantumCircuit;

fn main() {
    println!("=== 4-Qubit GHZ Entanglement State ===");
    let mut qc = QuantumCircuit::new(4);
    qc.h(0)
      .cx(0, 1)
      .cx(1, 2)
      .cx(2, 3);

    qc.draw();

    let res = qc.simulate(2048);
    println!("{}", res.to_display_string());
}
