# Fast, robust single-qubit gates on a transmon: Gaussian vs DRAG vs GRAPE

**A numerical study of pulse-level quantum control.** How short can an X gate on a superconducting qubit be before it leaks out of the qubit, and what does optimal control buy you once real-world calibration errors and decoherence are included?

*Hussain Zia · Bahria University, Karachi · December 2026*

[![ci](https://github.com/hussainzia/qubit-pulse-control/actions/workflows/ci.yml/badge.svg)](https://github.com/hussainzia/qubit-pulse-control/actions/workflows/ci.yml)

![Gate error and leakage vs gate duration for the four pulse families](figures/fig2_error_vs_duration.png)

## Abstract

A transmon qubit is not a true two-level system: it is a weakly anharmonic oscillator, and the drive that rotates |0⟩ ↔ |1⟩ also pushes population into |2⟩. I simulate a three-level transmon (anharmonicity α/2π = −200 MHz) driven by a 2 GS/s waveform generator with a 200 MHz amplitude limit, and compare four ways to build an X gate:

1. a **Gaussian** π-pulse,
2. **DRAG** (Derivative Removal by Adiabatic Gate) with a calibrated quadrature coefficient β,
3. **DRAG + detuning**, which also calibrates the drive frequency, and
4. **GRAPE** gradient optimal control with exact gradients.

The main findings:

- **At 20 ns the Gaussian pulse's error is dominated by a phase error, not by leakage.** Error is 6.8 × 10⁻³ with only 6 × 10⁻⁵ leakage, because level |2⟩ Stark-shifts the qubit during the pulse.
- **DRAG's two goals pull in different directions.** At 10 ns, the β that minimises gate error (0.48) is not the β that minimises leakage (1.00). This agrees with the experimental observation of Chen et al.
- **Calibrating the drive frequency as well as β** lowers DRAG's error by 1.3–11× across 6–40 ns.
- **GRAPE reaches numerically exact gates from 4.5 ns**, about 2× sooner than calibrated DRAG gets below 10⁻³ (10 ns). Below that, the 200 MHz amplitude limit makes every pulse fail: a *quantum speed limit* (3.3 × 10⁻³ error at 4 ns).
- **Robustness costs time.** A GRAPE pulse optimised for one exact set of parameters is as fragile as DRAG: its worst-case error over ±2 % amplitude and ±1 MHz frequency errors is about 6 × 10⁻⁴ at every duration. Optimising over an ensemble of parameters ("robust GRAPE") improves on that by only 1.3–3.6× for gates shorter than 12 ns, but by 15–500× from 12 ns up (1.3 × 10⁻⁶ at 20 ns).
- **With decoherence included** (T₁ = 50 µs, T₂ = 30 µs), GRAPE's best gate (5 ns, error 1.0 × 10⁻⁴) has half the error of the best calibrated DRAG gate (12 ns, 2.1 × 10⁻⁴), mainly because it is 2.4× shorter.

The study found a mistake in a textbook formula along the way. The standard expression for average gate fidelity of a noisy channel (Nielsen 2002) assumes no population leaves the qubit. With leakage it overestimates fidelity: 0.961 instead of 0.945 in one test case. The corrected expression is derived in [`qcontrol/fidelity.py`](qcontrol/fidelity.py) and verified against the exact unitary result to 10⁻¹².

## 1. Model

The transmon is truncated to its three lowest levels. In the frame rotating at the drive frequency (rotating-wave approximation),

```
H(t) = δ n + (α/2) n(n−1) + (Ωx(t)/2)(a + a†) + (Ωy(t)/2) i(a† − a)
```

with `n = a†a`, qubit–drive detuning `δ`, anharmonicity `α = ω₁₂ − ω₀₁ < 0` (Koch et al. 2007), and two drive quadratures Ωx (in phase) and Ωy (quadrature). The `|1⟩ ↔ |2⟩` matrix element is √2 times the `|0⟩ ↔ |1⟩` one, and only |α| separates the two transitions in frequency. Short pulses have broad spectra, so they drive both.

| Parameter | Value | Why |
|---|---|---|
| Anharmonicity α/2π | −200 MHz | typical transmon |
| Sample period | 0.5 ns (2 GS/s), zero-order hold | typical arbitrary waveform generator |
| Amplitude limit per quadrature | 200 MHz | keeps the drive in the regime where RWA and 3 levels are reasonable |
| T₁ / T₂ | 50 µs / 30 µs | typical of current devices |
| Target | X gate, `exp(−i π σx / 2)` | |

**Gate fidelity with leakage.** For a unitary `U` on all three levels I use the average fidelity over qubit input states (Pedersen et al. 2007), with `M = U_target† P U P`:

```
F = [ Tr(M M†) + |Tr M|² ] / 6
```

Leakage makes `P U P` non-unitary, which lowers `Tr(M M†)`. For noisy evolution (Lindblad master equation with collapse operators `√(1/T₁) a` and `√(2γφ) n`, where `γφ = 1/T₂ − 1/(2T₁)`), I use the Pauli-sum form, corrected for leakage:

```
F = [ Σⱼ Tr(U σⱼ† U† P E(σⱼ) P) + 2 Tr(P E(I) P) ] / 12
```

The textbook version has `4` in place of `2 Tr(P E(I) P)`. That is only right when the map preserves trace, which leakage breaks.

## 2. Methods

- **Gaussian.** Truncated Gaussian with σ = T/4, shifted to start and end at zero and scaled to area π.
- **DRAG** (Motzoi et al. 2009). Add a quadrature `Ωy(t) = −β Ω̇x(t) / α`. β is calibrated by scanning, the way it is in the lab.
- **DRAG + detuning.** Calibrate β and a constant drive-frequency offset together (Nelder–Mead), which cancels the Stark shift from |2⟩ (cf. Gambetta et al. 2011; Chen et al. 2016).
- **GRAPE** (Khaneja et al. 2005). The amplitudes of every 0.5 ns slice of both quadratures are free parameters, bounded by ±200 MHz and optimised with L-BFGS-B. Gradients are **exact**, using the Fréchet derivative of the matrix exponential rather than the usual first-order approximation. They are checked against finite differences in the tests. Each optimisation is warm-started from DRAG and from the Gaussian, plus random smooth starting pulses, and the best run is kept.
- **Robust GRAPE.** Optimise the mean fidelity over a 3 × 3 grid of amplitude scale ∈ {0.98, 1, 1.02} and qubit detuning ∈ {−1, 0, +1} MHz.

All numbers below are produced by [`experiments/run_all.py`](experiments/run_all.py). That script also rewrites the tables in this README, so the text and the code cannot drift apart.

## Results

<!-- RESULTS:START -->
**Coherent gate error** (no decoherence), X gate, 2 GS/s, |Ω| ≤ 200 MHz:

| Duration | Gaussian | DRAG | DRAG + detuning | GRAPE |
|---:|---:|---:|---:|---:|
| 3 ns | 5.3 × 10<sup>-1</sup> | 1.0 × 10<sup>-1</sup> | 9.9 × 10<sup>-2</sup> | 5.7 × 10<sup>-2</sup> |
| 4 ns | 4.0 × 10<sup>-1</sup> | 7.0 × 10<sup>-2</sup> | 6.4 × 10<sup>-2</sup> | 3.3 × 10<sup>-3</sup> |
| 5 ns | 2.8 × 10<sup>-1</sup> | 4.6 × 10<sup>-2</sup> | 3.8 × 10<sup>-2</sup> | < 10⁻¹² |
| 6 ns | 1.8 × 10<sup>-1</sup> | 2.8 × 10<sup>-2</sup> | 2.1 × 10<sup>-2</sup> | < 10⁻¹² |
| 7 ns | 1.1 × 10<sup>-1</sup> | 1.5 × 10<sup>-2</sup> | 1.0 × 10<sup>-2</sup> | < 10⁻¹² |
| 8 ns | 6.4 × 10<sup>-2</sup> | 7.1 × 10<sup>-3</sup> | 4.6 × 10<sup>-3</sup> | < 10⁻¹² |
| 10 ns | 2.7 × 10<sup>-2</sup> | 8.8 × 10<sup>-4</sup> | 3.8 × 10<sup>-4</sup> | < 10⁻¹² |
| 12 ns | 1.8 × 10<sup>-2</sup> | 3.0 × 10<sup>-4</sup> | 2.7 × 10<sup>-5</sup> | < 10⁻¹² |
| 15 ns | 1.2 × 10<sup>-2</sup> | 1.4 × 10<sup>-4</sup> | 2.1 × 10<sup>-5</sup> | < 10⁻¹² |
| 20 ns | 6.8 × 10<sup>-3</sup> | 4.4 × 10<sup>-5</sup> | 5.8 × 10<sup>-6</sup> | < 10⁻¹² |
| 25 ns | 4.3 × 10<sup>-3</sup> | 1.8 × 10<sup>-5</sup> | 2.2 × 10<sup>-6</sup> | < 10⁻¹² |
| 30 ns | 3.0 × 10<sup>-3</sup> | 8.7 × 10<sup>-6</sup> | 1.0 × 10<sup>-6</sup> | < 10⁻¹² |
| 40 ns | 1.7 × 10<sup>-3</sup> | 2.7 × 10<sup>-6</sup> | 3.3 × 10<sup>-7</sup> | < 10⁻¹² |

**With decoherence** (T₁ = 50 µs, T₂ = 30 µs): best duration and error per method:

| Method | Best duration | Error |
|---|---:|---:|
| Gaussian | 40 ns | 2.3 × 10<sup>-3</sup> |
| DRAG | 20 ns | 3.4 × 10<sup>-4</sup> |
| DRAG + detuning | 12 ns | 2.1 × 10<sup>-4</sup> |
| GRAPE | 5 ns | 1.0 × 10<sup>-4</sup> |

**Robustness vs duration**: worst-case error over ±2 % amplitude and ±1 MHz frequency error:

| Duration | DRAG + detuning | GRAPE | Robust GRAPE |
|---:|---:|---:|---:|
| 6 ns | 2.3 × 10<sup>-2</sup> | 6.1 × 10<sup>-4</sup> | 3.0 × 10<sup>-4</sup> |
| 8 ns | 6.3 × 10<sup>-3</sup> | 6.2 × 10<sup>-4</sup> | 4.6 × 10<sup>-4</sup> |
| 10 ns | 1.1 × 10<sup>-3</sup> | 6.2 × 10<sup>-4</sup> | 1.7 × 10<sup>-4</sup> |
| 12 ns | 7.2 × 10<sup>-4</sup> | 6.3 × 10<sup>-4</sup> | 4.3 × 10<sup>-5</sup> |
| 14 ns | 7.4 × 10<sup>-4</sup> | 6.4 × 10<sup>-4</sup> | 2.0 × 10<sup>-5</sup> |
| 16 ns | 6.9 × 10<sup>-4</sup> | 6.4 × 10<sup>-4</sup> | 2.8 × 10<sup>-5</sup> |
| 20 ns | 6.8 × 10<sup>-4</sup> | 6.5 × 10<sup>-4</sup> | 1.3 × 10<sup>-6</sup> |

**Robustness detail** (16 ns gate): worst-case error over each range:

| Method | Nominal | Amplitude ±2 % | Amplitude ±5 % | Frequency ±1 MHz | Frequency ±3 MHz |
|---|---:|---:|---:|---:|---:|
| DRAG + detuning | 1.1 × 10<sup>-5</sup> | 6.9 × 10<sup>-4</sup> | 4.1 × 10<sup>-3</sup> | 2.8 × 10<sup>-4</sup> | 2.9 × 10<sup>-3</sup> |
| GRAPE | < 10⁻¹² | 6.4 × 10<sup>-4</sup> | 4.0 × 10<sup>-3</sup> | 2.6 × 10<sup>-4</sup> | 2.9 × 10<sup>-3</sup> |
| Robust GRAPE | 4.2 × 10<sup>-7</sup> | 2.8 × 10<sup>-5</sup> | 1.8 × 10<sup>-4</sup> | 5.2 × 10<sup>-6</sup> | 7.0 × 10<sup>-5</sup> |

**DRAG calibration** at 10 ns: lowest gate error at β = 0.48, lowest leakage at β = 1.00.

**Speed limit**: the shortest duration on the grid where GRAPE reaches error < 10⁻⁴ is **4.5 ns** (3.5 ns → 2.1 × 10<sup>-2</sup>, 4 ns → 3.3 × 10<sup>-3</sup>, 4.5 ns → < 10⁻¹², 5 ns → < 10⁻¹², 5.5 ns → < 10⁻¹², 6 ns → < 10⁻¹²).
<!-- RESULTS:END -->

### Figures

| | |
|---|---|
| ![DRAG calibration](figures/fig1_drag_beta.png) | ![Pulses and level populations](figures/fig3_pulses.png) |
| **Fig. 1** DRAG calibration: the β that minimises gate error is not the β that minimises leakage. | **Fig. 3** Pulses and level populations at 6 ns. Both pulses pass through \|2⟩ mid-pulse (up to about 20 %). GRAPE times its quadrature so that population returns exactly by the end; calibrated DRAG leaves a residual. |
| ![Decoherence](figures/fig4_decoherence.png) | ![Robustness](figures/fig5_robustness.png) |
| **Fig. 4** With T₁/T₂ included, each method has a best duration. The dashed line is the error of simply waiting, T/(6T₁) + T/(3T₂). | **Fig. 5** Left: worst-case error vs duration. Middle and right: error vs amplitude and frequency errors for one duration. Shaded bands mark the range robust GRAPE was trained on. |

## 3. Discussion

**Why the Gaussian fails even when it barely leaks.** At long durations leakage is tiny, but the off-resonant |1⟩ ↔ |2⟩ coupling still shifts the qubit's frequency while the pulse is on. The gate ends up rotated about a slightly wrong axis. DRAG's quadrature term mainly fixes this phase error at β ≈ 0.5, while full leakage suppression needs β ≈ 1. A single β cannot do both, so adding the drive frequency as a second knob helps.

**What GRAPE is really good at.** In this idealised model GRAPE finds exact gates from 4.5 ns, about 2× faster than calibrated DRAG reaching 10⁻³. Fig. 3 shows how: it does not avoid |2⟩, it uses it, and brings the population back by the end. The limit at 4 ns and below comes from the amplitude bound, not from the optimiser. All restarts, including warm starts from DRAG, end at the same error there.

**The catch: robustness.** A nominally perfect GRAPE pulse lands on a sharp optimum (Fig. 5, the blue spike). A 2 % amplitude error or a 1 MHz frequency drift, both routine in a real lab between calibrations, brings it back to roughly DRAG's level. Robust GRAPE buys tolerance with time. At short durations the pulse has too little freedom to make its error flat across the calibration range. From 12 ns up it does, and at 16 ns its worst error drops 23× for amplitude errors and 50× for frequency drift. The trend is not perfectly smooth (14 ns comes out slightly better than 16 ns), which suggests the ensemble optimisation sometimes ends in a local optimum. More restarts would probably close that gap.

**Decoherence decides the operating point.** With T₁ = 50 µs and T₂ = 30 µs, each nanosecond costs about 1.4 × 10⁻⁵ of error, so every method has a best duration (Fig. 4): Gaussian 40 ns, DRAG 20 ns, DRAG + detuning 12 ns, GRAPE 5 ns. Shorter gates waste less coherence, and that is what GRAPE's speed is worth in practice. A natural follow-up is a robust GRAPE pulse near 12 ns: still shorter than DRAG's best, and tolerant of drift.

## 4. Limitations

- **Simplified electronics.** The pulses are piecewise constant with no filtering. Real control lines have finite bandwidth and distortion, so GRAPE pulses would need a bandwidth constraint or pre-distortion before running on hardware.
- **Simplified qubit model.** Three levels and the rotating-wave approximation are good at these drive strengths, but higher levels, counter-rotating terms and coupling to neighbouring qubits are ignored.
- **Fidelity counts virtual-Z gates as errors.** The fidelity metric treats any phase error as an error. Hardware often corrects Z phases for free ("virtual Z"), which would reduce the Gaussian and DRAG errors.
- **Single-qubit gates only.** Two-qubit gates, where leakage matters even more, are a natural next step.

## Reproduce

```bash
pip install -r requirements.txt
python -m pytest -q                       # 16 physics checks
python experiments/run_all.py             # full study: figures/, results/, README tables
python experiments/run_all.py --quick     # 1-minute smoke run (used in CI)
```

```
qcontrol/
  model.py      three-level transmon Hamiltonian, propagation, leakage
  pulses.py     Gaussian and DRAG
  fidelity.py   leakage-aware average gate fidelity (unitary and noisy)
  lindblad.py   T1 / T2 master equation, superoperator propagation
  grape.py      GRAPE with exact gradients; robust ensemble version
experiments/run_all.py   every experiment, figure and table in this report
tests/test_physics.py    Rabi formulas, unitarity, T1/T2 decay, gradient check,
                         fidelity-formula agreement, decoherence limit
results/summary.json     all numbers behind the figures
```

### What the tests check

The tests compare the simulator against known physics, not just against itself:

- **Rabi oscillations:** resonant and detuned, against the analytic formulas.
- **Pulse basics:** a π-area pulse on an ideal two-level qubit is an exact X gate, and every propagator is unitary.
- **Decoherence:** T₁ and T₂ decay match `exp(−t/T)` exactly, and waiting costs `t/(6T₁) + t/(3T₂)`, the first-order decoherence error.
- **Fidelity formulas:** the noisy and unitary formulas agree for noiseless evolution, including with leakage.
- **Optimiser:** GRAPE's exact gradients match finite differences to 10⁻⁸.

## References

1. J. Koch et al., *Charge-insensitive qubit design derived from the Cooper pair box*, Phys. Rev. A **76**, 042319 (2007).
2. F. Motzoi, J. M. Gambetta, P. Rebentrost, F. K. Wilhelm, *Simple pulses for elimination of leakage in weakly nonlinear qubits*, Phys. Rev. Lett. **103**, 110501 (2009).
3. J. M. Gambetta, F. Motzoi, S. T. Merkel, F. K. Wilhelm, *Analytic control methods for high-fidelity unitary operations in a weakly nonlinear oscillator*, Phys. Rev. A **83**, 012308 (2011).
4. Z. Chen et al., *Measuring and suppressing quantum state leakage in a superconducting qubit*, arXiv:1509.05470 (2015).
5. N. Khaneja, T. Reiss, C. Kehlet, T. Schulte-Herbrüggen, S. J. Glaser, *Optimal control of coupled spin dynamics: design of NMR pulse sequences by gradient ascent algorithms*, J. Magn. Reson. **172**, 296 (2005).
6. L. H. Pedersen, N. M. Møller, K. Mølmer, *Fidelity of quantum operations*, Phys. Lett. A **367**, 47 (2007).
7. M. A. Nielsen, *A simple formula for the average gate fidelity of a quantum dynamical operation*, Phys. Lett. A **303**, 249 (2002).

## License

MIT
