# wave-conservation

Version **0.1.2** (`Cargo.toml`). Edition 2021. `rust-version = "1.70"`. No crate dependencies. `#![forbid(unsafe_code)]`.

This crate integrates a damped graph wave equation with velocity Verlet, builds a few unweighted graphs, and estimates Laplacian eigenvalues by power iteration plus deflation. It also runs driven frequency sweeps and a handful of measurement helpers.

The public slogan “wave speed = √λ₂” does not match the measurement helper. `verify_wave_speed` records first-arrival hops per unit time at the midpoint. On a 30-node path that first-arrival speed is **1.225** (15 hops / 12.24 time units). The closed-form path-30 value of √λ₂ is **0.1047**. Those two numbers are a hop speed and a modal frequency; the crate treats them as the same quantity.

The crate is not a fluid solver and does not implement Navier–Stokes.

---

## What the stepper computes

`WaveState` stores a displacement vector, a velocity vector, an adjacency matrix, and a damping coefficient `γ` (default `0.0`).

The intended equation is

```text
d²u/dt² = −L u − γ du/dt
```

with `L = D − A`. `step(dt)` is velocity Verlet: half-step velocity, full-step position, half-step velocity. Acceleration is `−L u − γ v`. A private `laplacian_times` helper exists and is unused; `step` inlines the same Laplacian product.

With `γ = 0`, Verlet is the usual symplectic map for the undamped graph wave Hamiltonian. With `γ ≠ 0` the extra `−γ v` term is a damped step, not the symplectic map of the undamped Hamiltonian.

`pulse(node, amplitude)` adds to one displacement entry and ignores an out-of-range index.

---

## Spectral helpers and their limits

### `eigenvalues`

Builds `L = D − A`, then repeats power iteration and rank-one deflation `n` times, and sorts the collected values ascending. Power iteration starts from the fixed vector `(i+1)/n`. Comments mention QR, inverse iteration, Jacobi rotations, and a tridiagonal path method. Those methods are not implemented.

Because the start vector is fixed, deflation can leave extra near-zero values, and `eigs[1]` is then a numerical residue rather than the second Laplacian eigenvalue. Callers in this crate, including `verify_wave_speed`, `conservation_ratio`, the README examples, and `examples/tutorial.rs`, still read `eigs[1]` as λ₂. No test compares the returned list to a closed-form spectrum.

On a connected graph the Laplacian spectrum satisfies `0 = λ₁ < λ₂ ≤ … ≤ λₙ`. The code never checks connectivity. `resonance_frequencies` returns `√e` for every sorted eigenvalue after the first, so a spurious near-zero in slot 1 becomes a near-zero “resonance.”

### `fiedler_vector`

The comments say the function wants the eigenvector of λ₂ and mention inverse iteration. The loop multiplies by `L`, projects out the all-ones direction, and renormalizes. After the constant mode is removed, power iteration on a positive-semidefinite Laplacian moves toward the **largest** remaining eigenvalue λₙ, not toward λ₂.

A path of 3 nodes can still land on the Fiedler vector because the start vector is already an eigen-direction of that small Laplacian. Tests check length, or that a barbell vector has at least one positive and one negative entry. They do not check a Rayleigh quotient.

`fiedler_reflection` pulses the first node whose returned entry is negative. If that vector is a λₙ mode, the launch site is not a Fiedler cut.

### `conservation_ratio` (spectral)

`spectral::conservation_ratio` returns `eigs[1] / eigs[n-1]`. The formula is λ₂/λₙ only when `eigs[1]` really is λ₂ and `eigs[n-1]` really is λₙ. The function does not call a coherence bound. No other function computes a coherence lifetime from λ₂/λₙ.

`WaveState::conservation_ratio(e0)` is a different function: it returns `energy() / e0`.

### Frequency response

`frequency_response` builds a `WaveState` with damping `0.01`, overwrites `displacement[0] = sin(freq · t)` every step, warms up 3000 steps of `dt = 0.005`, then records the maximum absolute displacement over 2000 further steps. That is a driven, damped, clamped-node experiment. It is not the free wave equation.

`find_peaks` returns local maxima above a height, sorted by response. No function matches those peaks to `eigenvalues()`.

---

## Energy

`WaveState::energy` returns

```text
½ Σ vᵢ²  +  Σ_{i<j} Aᵢⱼ (uᵢ − uⱼ)²
```

The comment above the potential loop writes `½ uᵀ L u`. The loop omits that `½`. For the graph-wave Hamiltonian `½|v|² + ½ uᵀ L u`, the stored potential is twice the Hamiltonian potential.

On an undamped 20-node path, unit pulse at node 0, `dt = 0.002`:

| Steps | `energy()` start → end | Hamiltonian `½|v|² + ½ uᵀLu` start → end |
|------:|------------------------|------------------------------------------|
| 5000  | 1.0 → 0.756            | 0.5 → 0.500                              |
| 10000 | 1.0 → 0.753            | 0.5 → 0.500                              |

Verlet keeps the Hamiltonian nearly constant. The reported `energy()` drops by about 24% because of the missing `½`. The undamped unit test allows a 30% relative change of `energy()`, so that drop still passes.

`coherence()` is an average neighbor covariance of the displacement, divided by the global variance. It returns `1.0` when variance is tiny or when the graph has no edges.

---

## Experiments

Graph generators: `path_graph`, `cycle_graph`, `complete_graph`, `star_graph`, `barbell_graph`. Edges are weight `1.0`.

| Function | What it actually does |
|----------|------------------------|
| `verify_wave_speed` | Pulse node 0, `γ = 0.001`, `dt = 0.01`, up to 20000 steps. Predicted speed is `√eigs[1]`. Measured speed is midpoint index divided by the first time `|u_mid| > 0.01`. Stores energy and coherence every 50 steps. `cr` is final/initial **energy**, not λ₂/λₙ. `speed_error` is stored and never asserted inside the helper. |
| `cr_vs_coherence` | Runs `verify_wave_speed` on 7 graphs (path/cycle/star/complete of 10 nodes, barbell of two 5-cliques, path/cycle of 20) and returns `(report.cr, coherence_halflife)`. Those `cr` values are energy ratios. |
| `standing_waves` | Overwrites node 0 with `0.5 sin(freq · t)` for the requested step count, damping `0.001`, and returns the final displacement. |
| `fiedler_reflection` | Pulses the first negative entry of `fiedler_vector`, runs 15000 steps, and reports coherence half-life. Wave speed fields are left at 0. |
| `interference_pattern` | Pulses both ends and records displacement every 50 of 5000 steps. |

Coherence half-life is the first sampled step at which coherence falls below half its first sample, or the max step count if that never happens.

On path-30, `verify_wave_speed` first sees `|u_15| > 0.01` at step 1224, time 12.24, measured speed **1.225**. Closed-form √λ₂ for that path is **0.1047**. The crate’s own `eigs[1]` on long paths is often near 0, so `predicted_speed` can fall below `0.01`. The unit test `test_wave_speed_sqrt_lambda2` accepts either a 50% relative error **or** `predicted_speed < 0.01`.

---

## Architecture

```text
adjacency → WaveState::step (velocity Verlet)
                 │
                 ├─ energy(), coherence(), conservation_ratio(e0)
                 │
spectral::eigenvalues / fiedler_vector / frequency_sweep
                 │
experiments::{verify_wave_speed, cr_vs_coherence, standing_waves,
              fiedler_reflection, interference_pattern}
```

`src/lib.rs` exports `spectral`, `wave`, `experiments`, `eigenvalues`, and `WaveState`. `src/main.rs` prints the five experiments on a 20-node path.

---

## Quick start

```rust
use wave_conservation::wave::WaveState;
use wave_conservation::spectral;
use wave_conservation::experiments;

let adj = experiments::path_graph(20);

let eigs = spectral::eigenvalues(&adj);
// eigs is sorted, but eigs[1] is not a reliable λ₂ on this path.
println!("eigs[1] = {:.4}", eigs[1]);
println!("sqrt(eigs[1]) = {:.4}", eigs[1].sqrt());

let mut wave = WaveState::new(adj).with_damping(0.001);
wave.pulse(0, 1.0);
let e0 = wave.energy();

for _ in 0..1000 {
    wave.step(0.01);
}

// WaveState::conservation_ratio is E_now / E_initial, not λ₂/λₙ.
println!("energy ratio: {:.4}", wave.conservation_ratio(e0));
```

---

## Tutorial notes

The original tutorial programs still compile against this API. Read their printed labels with the limits above.

1. **Path pulse.** `WaveState` on `path_graph(20)` with a pulse at node 0 does move displacement to other nodes. That is a propagation check, not a spectral measurement.

2. **“Wave speed = √λ₂”.** `verify_wave_speed(&path_graph(30))` prints `predicted_speed = √eigs[1]` and a first-arrival hop speed. Those two outputs are not the same physical quantity, and `eigs[1]` is not a reliable λ₂.

3. **Standing waves.** `standing_waves` drives node 0 at a chosen frequency and returns the final displacement. A large amplitude shows that the driven system moved. It does not by itself identify a Laplacian mode.

4. **Frequency sweep.** Peaks are local maxima of the driven response. The crate does not assert that peak frequencies equal `√λᵢ`.

5. **“CR vs coherence”.** `cr_vs_coherence()` returns energy ratios from `verify_wave_speed`, paired with coherence half-lives. Comments that say “complete graph CR ≈ 1.0” describe spectral λ₂/λₙ, which this function does not return.

6. **Energy printout.** An undamped run that prints `WaveState::energy` will show drift from the missing potential `½`, even while the Hamiltonian stays nearly constant.

7. **Graph zoo.** Printing `eigs[1]`, `eigs[n-1]`, and `spectral::conservation_ratio` reports whatever the power-iteration list contains. Treat those three numbers as outputs of that estimator.

---

## API

### `wave`

| Type/Method | Description |
|-------------|-------------|
| `WaveState::new(adj)` | Zero displacement and velocity; damping `0.0` |
| `.with_damping(γ)` | Set damping |
| `.pulse(node, amplitude)` | Add to one displacement entry |
| `.step(dt)` | One velocity-Verlet step of `−L u − γ v` |
| `.energy()` | `½ Σ vᵢ² + Σ_{i<j} Aᵢⱼ (Δu)²` (potential `½` omitted) |
| `.coherence()` | Average neighbor covariance of displacement |
| `.conservation_ratio(e₀)` | `energy() / e₀` |
| `WaveReport` | Experiment record: energies, coherences, speeds, half-life, `cr` |

### `spectral`

| Function | Description |
|----------|-------------|
| `eigenvalues(&adj)` | Power iteration + deflation, sorted ascending |
| `fiedler_vector(&adj)` | Power iteration on `L` after projecting out constants |
| `conservation_ratio(&adj)` | `eigs[1] / eigs[n-1]` from `eigenvalues` |
| `resonance_frequencies(&adj)` | Square roots of `eigenvalues` after skipping the first entry |
| `frequency_response(&adj, freq)` | Driven damped max amplitude at one frequency |
| `frequency_sweep(&adj, min, max, steps)` | Response curve |
| `find_peaks(&sweep, threshold)` | Local maxima above a height |

### `experiments`

| Function | Description |
|----------|-------------|
| `path_graph(n)` | Path adjacency |
| `cycle_graph(n)` | Cycle adjacency |
| `complete_graph(n)` | Complete adjacency |
| `star_graph(n)` | Star adjacency, center node 0 |
| `barbell_graph(k)` | Two `k`-cliques plus one bridge; `2k` nodes |
| `verify_wave_speed(&adj)` | First-arrival midpoint speed vs `√eigs[1]` |
| `cr_vs_coherence()` | Energy ratio vs coherence half-life on 7 graphs |
| `standing_waves(&adj, freq, steps)` | Driven displacement after `steps` |
| `fiedler_reflection(&adj)` | Pulse at the first negative `fiedler_vector` entry |
| `interference_pattern(&adj)` | Two-end pulse snapshots |

---

## Tests

The source defines **23** `#[test]` functions: **16/23** in `src/spectral.rs` and **7/23** in `tests/integration.rs`. `src/wave.rs`, `src/experiments.rs`, `src/lib.rs`, and `src/main.rs` define no `#[test]`. The `lib.rs` doctest runs a short pulse loop and asserts nothing.

```bash
cargo test
```

What the tests actually pin:

- Pulse writes a displacement; one Verlet step changes node 0; damping can reduce a displacement square-sum.
- After a long path run, one interior node has moved.
- Undamped `energy()` on path-20 stays within 30% of its start value.
- Path-30 `verify_wave_speed` passes if the speed error is below half the predicted speed, or if predicted speed is below `0.01`.
- `cr_vs_coherence` passes if complete-graph energy ratio ≥ path energy ratio, or if path half-life is positive.
- Driven amplitude, nonempty sweep peaks, barbell half-life `> 0`, Fiedler length or sign counts, CR in `[0, 1]`, and `|eigs[0]|` below `0.5` or `1.0` are loose checks.
- `resonance_frequencies` is checked against `√e` squared, which restates the helper.
- Pure kinetic energy `0.5` is checked; the missing potential `½` is not.

No test compares `eigenvalues` to a closed-form spectrum, checks `fiedler_vector` against λ₂, or checks spectral CR against λ₂/λₙ.

`examples/contract_example.rs` asserts `eigs[1] > 0.0` and a one-step energy ratio `≤ 1.01`. A near-zero residue still satisfies `eigs[1] > 0.0`.

Examples in the tree: `examples/basic.rs` (prints a one-line pointer), `examples/tutorial.rs`, `examples/advanced.rs`, `examples/contract_example.rs`.

---

## Installation

```toml
[dependencies]
wave-conservation = "0.1.2"
```

Or from the GitHub repository:

```toml
[dependencies]
wave-conservation = { git = "https://github.com/SuperInstance/wave-conservation" }
```

`Cargo.toml` points `documentation` at `https://docs.rs/wave-conservation`. crates.io serves 0.1.2, 0.1.1, and 0.1.0.

## Related crates

- **[heat-spectral](https://github.com/SuperInstance/heat-spectral)** — heat diffusion on graphs
- **[analog-spectral](https://github.com/SuperInstance/analog-spectral)** — analog eigenvalue computation and dials
- **[dial-ecology](https://github.com/SuperInstance/dial-ecology)** — Lotka–Volterra competition for traditions

## Limits

- First-arrival hop speed is not √λ₂.
- `eigs[1]` is not a reliable λ₂ for the graphs used in the examples.
- `fiedler_vector` power-iterates `L` after removing constants, so it tracks the large end of the remaining spectrum except by accident of the start vector.
- Spectral CR and `WaveReport.cr` are different quantities that share a name.
- `energy()` is not the graph-wave Hamiltonian.
- Frequency-sweep peaks are not matched to eigenvalues.
- There is no continuum wave equation, no 3D mesh, and no Navier–Stokes residual.

`CONTRACT.md` still repeats the √λ₂ and CR slogans and says it was generated by `scripts/generate_contract.py`. That script is not in the tree.

---

## Proving ground

Measured on 2026-12-30 while reviewing this README:

- cargo test (CARGO_BUILD_JOBS=2): 23 unit/integration tests passed, 0 failed (16 in `src/spectral.rs`, 7 in `tests/integration.rs`), plus 1 doc-test passed.
- cargo clippy --all-targets: rc=0, 38 warning lines.
- cargo build --examples: rc=0.
- The path-30 numbers in this README (`wave_speed` 1.2255, closed-form √λ₂ 0.1047, `predicted_speed` 0.000003, energy 1.0 → 0.756 at 5000 steps) were reproduced by running the crate, not copied from a previous document.

## License

`Cargo.toml` says MIT. The repository tree lists a `LICENSE` file. GitHub repository metadata lists the MIT license.
