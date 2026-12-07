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
