# Archived -- superseded by a multi-core version
## 2D Ising Model Simulation

A real-time interactive simulation of the two-dimensional ferromagnetic Ising model,
written in C17 using SDL2. Implements both the Metropolis single-spin-flip algorithm
and the Wolff cluster algorithm, with live measurement of thermodynamic observables
and scrolling history plots.

---

## Background

The Ising model is the simplest system that undergoes a continuous (second-order)
phase transition. A 2D square lattice of spins s_i = ±1 interacts via the Hamiltonian:

```
H = -J Σ s_i s_j
```

where the sum runs over nearest-neighbor pairs. Below the critical temperature T_c
the system spontaneously magnetizes (ferromagnetic phase); above T_c thermal
fluctuations destroy long-range order (paramagnetic phase).

The 2D square lattice is one of the few exactly solved models in statistical
mechanics. Onsager's 1944 solution gives the critical temperature exactly:

```
k_B T_c = 2J / ln(1 + √2) ≈ 2.2692 J
```

and the critical exponents: β = 1/8 (magnetization), γ = 7/4 (susceptibility),
ν = 1 (correlation length), with a logarithmic divergence in specific heat.

Units throughout: J = k_B = 1. Temperature is in units of J/k_B.

---

## Features

- **512×512 spin lattice** — 262,144 spins, rendered as a pixel-mapped texture
  (one SDL texture upload per frame, not per-pixel draw calls)
- **Metropolis algorithm** — single-spin-flip with a 5-entry Boltzmann lookup
  table (ΔE can only take values {−8,−4,0,+4,+8}J, so exp() is never called
  in the hot loop)
- **Wolff cluster algorithm** — single-cluster BFS flip using a generation
  counter to avoid memset; eliminates critical slowing-down near T_c
- **Live observables** — instantaneous and time-averaged magnetization |m|,
  energy per spin e, magnetic susceptibility χ, specific heat C_v
- **Scrolling history plots** — |m|, e, χ, C_v over recent history
- **Temperature control** — scroll wheel or arrow keys, with T_c marker
- **Hot/cold restarts** — hot start (random) or cold start (all aligned)
- **Video recording** — press V to pipe raw frames into ffmpeg and write an MP4

---

## Dependencies

| Library | Purpose |
|---------|---------|
| SDL2 | window, renderer, events |
| SDL2_ttf | text rendering |
| ffmpeg | video recording (runtime only) |

### Installing dependencies

**macOS (Homebrew)**
```bash
brew install sdl2 sdl2_ttf ffmpeg
```

**Debian / Ubuntu**
```bash
sudo apt install libsdl2-dev libsdl2-ttf-dev ffmpeg
```

**Arch Linux**
```bash
sudo pacman -S sdl2 sdl2_ttf ffmpeg
```

**Fedora**
```bash
sudo dnf install SDL2-devel SDL2_ttf-devel ffmpeg
```

---

## Building

```bash
make -f Makefile_ising
```

Or manually:

```bash
gcc -O3 -std=c17 ising.c -o ising \
    $(pkg-config --cflags --libs sdl2 SDL2_ttf) -lm
```

Note: `-O3` rather than `-O2` — the inner Monte Carlo loop benefits
from aggressive optimization.

---

## Running

```bash
./ising
```

The simulation starts at T = 1.5 T_c (paramagnetic phase). Scroll down to
cool through the critical point and watch the phase transition happen in real time.

---

## Controls

| Input | Action |
|-------|--------|
| **Scroll wheel** | Change temperature |
| **↑ / ↓** | Change temperature (fine, ±0.05 J/k_B) |
| **+** / **-** | Increase / decrease sweeps per frame |
| **W** | Toggle Wolff ↔ Metropolis algorithm |
| **H** | Hot start — randomize all spins |
| **C** | Cold start — align all spins (+1) |
| **R** | Reset accumulators (keep current spin state) |
| **V** | Start / stop video recording |
| **Q** or **Esc** | Quit |

---

## Suggested experiments

**Watch the phase transition:**
Start at default T ≈ 3.4 (above T_c). Scroll down slowly. Near T_c ≈ 2.269
the domain structure becomes scale-invariant — fractal-like, with domains of
every size. The susceptibility χ peaks and the magnetization |m| drops to zero.
Continue cooling to see large ordered domains form.

**Critical slowing-down:**
Near T_c with Metropolis, the system equilibrates very slowly — the correlation
time diverges as τ ~ |T − T_c|^{−2.17}. You can see this as the history plots
becoming sluggish and noisy right at T_c. Switch to Wolff (W key) and watch
the equilibration speed up dramatically.

**Metastability and coarsening:**
Press H for a hot start, then immediately scroll to T = 0.5. The system freezes
with many small domains that cannot easily merge at low temperature. The domain
walls wander slowly — this is Lifshitz-Allen-Cahn coarsening, where the typical
domain size R grows as t^{1/2}. You can watch it proceed but it takes a very
long time to reach the single-domain ground state. This is why real magnets have
magnetic domains after rapid cooling.

**Spontaneous symmetry breaking:**
Press C for a cold start at low T. The system is in a single-domain state.
Now raise T slowly through T_c. Watch the ordered phase disorder. Cool back
down and the system will generally land in a different domain configuration —
it chooses up or down spontaneously, with no external bias.

**Measure β = 1/8:**
Cool to several temperatures below T_c and read off ⟨|m|⟩ after equilibration.
Plot ⟨|m|⟩ vs (T_c − T) on a log-log scale. The slope should approach 1/8 = 0.125
as T → T_c from below. This is Onsager's exact result.

---

## Algorithms

### Metropolis

Standard single-spin-flip Metropolis-Hastings satisfying detailed balance with
respect to the Boltzmann distribution P ∝ exp(−H/T):

```
for k = 0..N-1:
    pick random spin (i,j)
    compute ΔE = 2 J s_{ij} (s_{i+1,j} + s_{i-1,j} + s_{i,j+1} + s_{i,j-1})
    if ΔE ≤ 0: flip
    else: flip with probability exp(−ΔE/T)
```

ΔE can only take 5 values {−8,−4,0,+4,+8}J, so the Boltzmann factors are
precomputed into a 5-entry lookup table at each temperature change. The inner
loop contains no transcendental function calls.

One sweep = N attempted flips (one per spin on average).

### Wolff

Single-cluster algorithm (Wolff 1989). Grows a cluster of aligned spins from
a random seed and flips the entire cluster at once:

```
pick random seed spin s0 at (i0, j0)
flip s0
BFS: for each neighbor with spin == s0:
    add to cluster with probability p = 1 - exp(-2J/T)
    if added: flip immediately
```

Cluster flips decorrelate the system much faster near T_c because a single
update changes O(ξ^d) spins where ξ is the correlation length. The dynamic
critical exponent drops from z ≈ 2.17 (Metropolis) to z ≈ 0.25 (Wolff),
essentially eliminating critical slowing-down.

Implementation uses a generation counter array to mark visited spins,
avoiding memset on every cluster step.

---

## Observables

All observables are computed as running averages since the last accumulator
reset (R key or temperature change):

```
|m|  = (1/N) |Σ s_i|              magnetization per spin
e    = -(J/N) Σ s_i s_j           energy per spin (nn pairs)
χ    = N (⟨m²⟩ - ⟨|m|⟩²) / T    magnetic susceptibility
C_v  = N (⟨e²⟩ - ⟨e⟩²) / T²    specific heat per spin
```

χ and C_v diverge (or peak, on a finite lattice) at T_c. The finite-size
rounding of these peaks can be used to extract T_c and critical exponents
via finite-size scaling — a standard technique in computational physics.

---

## Video recording

Press **V** to begin recording. A blinking **● REC** indicator appears
top-right. Press **V** again to stop. Output is written to the current
directory as:

```
ising_YYYYMMDD_HHMMSS.mp4
```

Encoding: H.264, CRF 18 (near-lossless), 60 fps, yuv420p.
Requires `ffmpeg` in your PATH.

---

## Physics notes

### Universality

The critical exponents of the 2D Ising model (β=1/8, γ=7/4, ν=1) apply not
just to this lattice model but to any system in the same universality class —
determined solely by dimensionality (d=2) and order parameter symmetry (Z₂,
scalar). Real materials in this class include uniaxial ferromagnets with strong
single-axis anisotropy and certain adsorbed monolayers.

The 3D Ising universality class (β≈0.3265, γ≈1.2372) describes liquid-gas
critical points, binary alloy order-disorder transitions, and uniaxial 3D
ferromagnets — all with the same exponents despite completely different
microscopic physics. This universality is explained by Wilson's renormalization
group: different microscopic models flow to the same RG fixed point under
coarse-graining if they share the same symmetry and dimensionality.

### Spontaneous symmetry breaking

The Hamiltonian is symmetric under global spin flip (s_i → −s_i for all i).
Below T_c this symmetry is spontaneously broken: the system chooses one of
two degenerate ground states (net up or net down magnetization). The choice
is determined by infinitesimal fluctuations during cooling — in a finite
system you can observe the magnetization occasionally flip sign near T_c,
but in the thermodynamic limit N→∞ the tunneling time between ground states
diverges and the symmetry breaking becomes permanent.

### Finite size effects

On a finite L×L lattice, true long-range order and sharp phase transitions
are replaced by smooth crossovers. The susceptibility peak occurs slightly
below the infinite-lattice T_c and scales as χ_max ~ L^{γ/ν}. The
magnetization does not strictly vanish above T_c on a finite lattice.
These finite-size effects are most visible near T_c and diminish as L → ∞.

---

## References

- E. Ising, *Beitrag zur Theorie des Ferromagnetismus*, Z. Phys. 31, 253 (1925)
- L. Onsager, *Crystal Statistics I*, Phys. Rev. 65, 117 (1944) — exact solution
- C.N. Yang, *The Spontaneous Magnetization of a 2D Ising Model*, Phys. Rev. 85, 808 (1952) — exact β=1/8
- U. Wolff, *Collective Monte Carlo Updating for Spin Systems*, PRL 62, 361 (1989)
- K.G. Wilson, *Renormalization Group and Critical Phenomena*, Phys. Rev. B 4, 3174 (1971)
- N. Goldenfeld, *Lectures on Phase Transitions and the Renormalization Group* (1992) — best pedagogical reference
