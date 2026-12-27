// Compile-verified copy of the CONTRACT.md example.
fn main() {
    use wave_conservation::{experiments, spectral, wave::WaveState};
    let adj = experiments::path_graph(20);
    let eigs = spectral::eigenvalues(&adj);
    let mut wave = WaveState::new(adj).with_damping(0.001);
    wave.pulse(0, 1.0); let e0 = wave.energy(); wave.step(0.01);
    assert!(eigs[1] > 0.0 && wave.conservation_ratio(e0) <= 1.01);
}
