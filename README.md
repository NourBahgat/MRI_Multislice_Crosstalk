# Multislice Crosstalk in Spin-Echo MRI: a Bloch Simulation

This project models **slice crosstalk** in multislice spin-echo imaging by solving the Bloch equations numerically.
In a multislice scan, slices are acquired one after another within the same TR.
The RF pulses used for one slice are not perfectly selective, so they partly saturate or invert the magnetisation of the neighbouring slices.
Those neighbours then have less longitudinal magnetisation when their own turn comes, so their signal drops.
The simulation reproduces this effect and quantifies it with two measures from the reference paper: the slice signal $S$ and the phase dispersion $D$.

The model is built in stages, and each stage is checked by tests before the next one starts.
This README is updated after each stage.

| Stage | Content | Status |
|---|---|---|
| 1 | Hard-pulse spin echo, no gradients | done |
| 2 | Bloch operators (`src/bloch.py`) and their tests | done |
| 3 | Sinc RF pulses, slice selection, slice profiles | done |
| 4 | Single-slice spin echo: crushers, 180° gradient choice, $S$ and $D$ | done |
| 5 | Multislice loop: crosstalk between slices | done (first pass; steady state in 11b) |
| 6 | Acquisition order: sequential vs interleaved | done (first pass; steady state in 11b) |
| 7–10 | Reproducing the paper's Tables 1–4 (33-run sweep, comparison, checks) | done (re-run with the frame RF method) |
| 11a | Sensitivity tests for the dispersion and ±2π mismatches; exact slice-offset RF; one g rule | done |
| 11b | Extensions: steady state (E5) and T1 sweep (E6) | done |
| ext | Model-based crosstalk correction with a mismatched model (Part B, B-steady) | done |
| ext | Crosstalk decomposition: neighbours' 90° vs 180° | done |
| ext | Hamming-windowed sinc vs the paper's plain sinc | done |
| ext | Digital phantom: three tissues, B1 error, synthetic brain images | done |

### Key findings so far

All numbers below are for $N_S$ = 13 and a 20 % gap, as a percentage of the single-slice signal $S_0$, unless stated otherwise.

1. **Reproduction of the paper.**
   - ±3π matches the paper's mean signal to within 0.3 percentage points (pp): interleaved 96.70 vs 96.91, sequential 95.83 vs 96.10.
   - ±4π is within 1 pp.
   - ±2π is 4–6 pp below the paper with the default 180° gradient rule (frac 0.95).
   - One rule for all pulses fits best at frac 0.93 (RMS error 1.04 pp). It brings ±2π within 2 pp but pushes ±3π and ±4π above the paper.
2. **Phase dispersion.** Our $D/D_0$ stays at about 1, whereas the paper reports $D/D_0$ > 1.4 that rises with $N_S$. None of the variants tested in Stage 11a reproduces this, so it is still open.
3. **What causes the crosstalk.** 98–99 % of the loss on a slice comes from the neighbours' 180° pulses, whose band (gradient scale $g$ < 1) is wider than the slice. The neighbours' 90° sidelobes cost only 0.1–0.3 %.
4. **Acquisition order.**
   - In the first pass, interleaved gives the higher mean, but it splits the slices into a clean class and a damaged class (CV 3.7 % vs 1.3 % for ±3π).
   - In steady state the two classes level out (interleaved CV 0.9 %), and interleaved stays at least as good as sequential.
5. **T1.**
   - Sequential crosstalk hardly depends on T1, because almost nothing recovers in 35 ms.
   - Interleaved damage grows with T1, so its advantage shrinks from 1.5 pp at 400 ms to 0.2 pp at 4000 ms.
   - The two orders' means do not cross between 400 and 4000 ms.
6. **Model-based correction.**
   - Dividing each slice by its predicted crosstalk factor is exact when the model matches the scanner.
   - It absorbs T1 errors in sequential order, and in steady state in both orders.
   - It does not absorb a 10 % B1 error or a ±0.05 error in the 180° gradient scale (residual CV up to 2–5 % for ±2π).
7. **Numerics.** The exact slice-offset RF method (`method='frame'`) removes the $\Delta t^2$ phase error for off-centre slices. A slice at 60 mm gives exactly 100.0000 % of $S_0$.
8. **Hamming window.** It removes the far sidelobes but widens the slice edges, so it is not better by default. At equal slice width, ±4π improves (sequential loss 6.1 % → 3.5 %), ±2π is about unchanged and ±3π gets slightly worse (4.2 % → 5.6 %). With Hamming the best pulse is therefore ±4π, not the paper's ±3π.
9. **Digital phantom (±3π).**
   - The interleaved odd/even gap of the first pass grows with T1: white matter 6.7, gray matter 7.0, CSF 8.0 pp.
   - One gray-matter correction leaves at most 0.3 % error in white matter and 1.6 % in CSF when B1 is right, but up to 9.5 % when B1 is 15 % too high.

---

## How to run

```bash
python -m venv .venv
.venv/Scripts/python.exe -m pip install -r requirements.txt     # Windows; use .venv/bin/python elsewhere

# tests (112 tests, about 3 minutes; test_core and test_phantom need the saved results)
.venv/Scripts/python.exe -m pytest -v -s tests

# experiments: run from the project root, as modules
.venv/Scripts/python.exe -m experiments.stage1_spin_echo
.venv/Scripts/python.exe -m experiments.stage3_profiles
.venv/Scripts/python.exe -m experiments.stage4_single_slice      # add --rescan to recompute g_opt
.venv/Scripts/python.exe -m experiments.stage4_g_match
.venv/Scripts/python.exe -m experiments.stage5_multislice
.venv/Scripts/python.exe -m experiments.stage6_order          # about 3.5 minutes
.venv/Scripts/python.exe -m experiments.core_sweep            # 33 runs, about 10 minutes, resumable (--force to redo)
.venv/Scripts/python.exe -m experiments.core_tables           # reads results only: tables.md and figures/core
.venv/Scripts/python.exe -m experiments.sens_dispersion       # about 5 minutes, resumable
.venv/Scripts/python.exe -m experiments.sens_n2               # about 18 minutes, resumable
.venv/Scripts/python.exe -m experiments.rule_scan             # about 25 minutes, resumable
.venv/Scripts/python.exe -m experiments.core_sweep --set paper_fit   # NS 13 runs with the paper-fit g
.venv/Scripts/python.exe -m experiments.ext_steady_state      # E5, about 25 minutes, resumable
.venv/Scripts/python.exe -m experiments.ext_t1_sweep          # E6, about 25 minutes, resumable (--no-steady: first pass only)
.venv/Scripts/python.exe -m experiments.ext_correction        # about 25 minutes with B-steady, resumable (--n 2 / --n 3 to split Part B)
.venv/Scripts/python.exe -m experiments.ext_decomposition     # about 12 minutes, resumable (--n N to split)
.venv/Scripts/python.exe -m experiments.ext_window            # Hamming window, resumable (--n N to split, --plot: tables and figures only)
.venv/Scripts/python.exe -m experiments.ext_phantom           # digital phantom, Parts A and B, resumable (--workers N, default 8)
.venv/Scripts/python.exe -m experiments.ext_phantom_images    # synthetic brain images (Part C); reads the Part A and B runs
```

```
src/bloch.py        Bloch operators: rotate, relax, grad_lobe, hard_pulse, apply_rf; default parameters P
src/pulses.py       sinc_pulse, slice-select gradient g90, small-tip profile
src/sequence.py     spin_echo, crushers, g180 optimisation and cache, multislice loop;
                    switches: n_TR, spoil, b1_scale, play_90/play_180 (spin_echo), neighbour_mode/target
src/metrics.py      FWHM, slice signal S and phase dispersion D, run summary (mean, SD, CV)
experiments/        one script per stage, writing to figures/
tests/              pytest tests for each module
results/g180.json   cached 180° gradient scales (see Stage 4)
results/stage6_order.json   per-slice results of Stage 6 with all parameters
results/paper_tables.json   the paper's Tables 1-4 (absolute values)
results/core/       core sweep: runs/*.json, profiles/*.npz, tables.md
src/results_io.py   loading the sweep results and the paper's tables
src/runner.py       run one configuration and save it (resumable); used by the sensitivity studies
results/sens/       sensitivity runs and verdicts.json
results/rule/       one-rule g scan runs (Stage 11a wrap-up); best rule stored as paper_fit_rule in g180.json
results/core_fit/   NS 13 runs with the paper-fit g values
src/phantom.py      phantom tissues (T1, T2, sources), B1 levels, columns, display image
src/synth.py        synthetic images: BrainWeb plane or ellipse fallback, tissue lookup
src/ext.py          multi-TR runs with per-TR S and D (extensions)
results/ext/runs/        steady-state and T1-sweep runs (E5, E6, B-steady)
results/ext/correction/  correction runs and summary.json
results/ext/decomp/      90/180 decomposition runs, Mz before the target, summary.json
results/ext/window/      Hamming runs (one file per n), g values, tables.md
results/ext/phantom/     phantom runs (one file per column), summary.csv, h4_residual_vs_b1.csv
figures/            one folder or file set per stage: figures/core, figures/sens, figures/ext
```

## Parameters and conventions

All quantities are in SI units (s, T, m, rad). The default parameters are the paper's values:

| Symbol | Value | Meaning |
|---|---|---|
| $T_1$, $T_2$ | 0.809 s, 0.101 s | relaxation times |
| $M_0$ | 1 | equilibrium magnetisation |
| TE | 18 ms | echo time |
| TR, TR<sub>min</sub> | 455 ms, 35 ms | repetition time; time slot for one slice |
| thk | 5 mm | slice thickness |
| $\tau$ | 0.75 ms | sinc lobe width (zero-crossing spacing) |
| $\Delta t$ | 5 µs | simulation time step |
| $\gamma$ | $2\pi \cdot 42.577\times10^6$ rad/s/T | proton gyromagnetic ratio |

**Bloch equation.** Written in the rotating frame, with $\mathbf b = \gamma \mathbf B$ in rad/s:

```math
\frac{d\mathbf M}{dt} = \mathbf M \times \mathbf b
- \begin{pmatrix} M_x/T_2 \\ M_y/T_2 \\ (M_z - M_0)/T_1 \end{pmatrix}.
```

**Sign convention.** With $\gamma > 0$, spins precess clockwise (left-handed) about the field.
Over a step $\Delta t$ in which $\mathbf b$ is constant, the field term is an exact rotation by $\theta = |\mathbf b|\Delta t$ about $\mathbf n = \mathbf b/|\mathbf b|$:

```math
\mathbf M' = \mathbf M\cos\theta - (\mathbf n\times\mathbf M)\sin\theta + \mathbf n(\mathbf n\cdot\mathbf M)(1-\cos\theta).
```

This is Rodrigues' formula with the sign of the $\sin$ term flipped.
One consequence: a 90° pulse about $+y$ takes $+z$ to $-x$.

**Relaxation.** Relaxation over a time $t$ is applied exactly:

```math
M_{x,y} \leftarrow M_{x,y}\,e^{-t/T_2},\qquad
M_z \leftarrow M_z\,e^{-t/T_1} + M_0\,(1-e^{-t/T_1}).
```

**Time stepping.** Each time step applies the rotation and then the relaxation.
This is a first-order operator splitting, so its error is proportional to $\Delta t$ (verified in Stage 2).

---

## Stage 1: Ideal spin echo

`experiments/stage1_spin_echo.py`

**Setup.**
- 201 isochromats with frequency offsets $\Delta f$ spread evenly over $-50 \ldots +50$ Hz. They stand in for field inhomogeneity.
- An instantaneous 90° pulse about $y$ at $t=0$, and an instantaneous 180° pulse about $x$ at TE/2 = 9 ms.
- Free precession between the pulses, with exact relaxation.

**Signal.** The recorded signal is the normalised vector sum of the transverse magnetisation:

```math
S(t) = \frac{1}{N}\Big|\sum_j (M_{x,j} + iM_{y,j})\Big|.
```

**Analytic solution.** The 180° pulse reverses the phase each isochromat has gained, so the phases unwind and all isochromats realign at TE.
For $N$ evenly spaced offsets (spacing $\delta f$), the sum of phasors is a Dirichlet kernel:

```math
S(t) = \left|\frac{\sin(N\pi\,\delta f\,\tau)}{N\sin(\pi\,\delta f\,\tau)}\right| e^{-t/T_2},
\qquad
\tau = \begin{cases} t, & t < \mathrm{TE}/2 \\ |t-\mathrm{TE}|, & t > \mathrm{TE}/2 \end{cases}
```

Here $\tau$ is the effective dephasing time.

**Results.**
- The simulation matches this formula to $2\times10^{-15}$.
- The echo height is $e^{-\mathrm{TE}/T_2} = 0.8368$.
- The phase coherence $C = |\sum M_{xy}| / \sum |M_{xy}|$ equals exactly 1 at $t = $ TE.
- The maximum of $|S|$ comes 0.30 ms *before* TE. Near TE the kernel is flat, but $e^{-t/T_2}$ still has a slope, so their product peaks slightly early:

```math
\Delta t_{\max} \approx -\frac{3}{T_2(\pi B)^2} = -0.298\ \text{ms},\qquad B = N\delta f.
```

![Stage 1 signal](figures/stage1_signal.png)

The phase fan below shows 7 isochromats. They dephase, the 180° pulse mirrors them about the $x$ axis, and they refocus on $-x$ at TE.

![Stage 1 fan](figures/stage1_fan.png)

---

## Stage 2: Bloch operators

`src/bloch.py`, `tests/test_bloch.py`

The operators are:
- `rotate(M, bx, by, bz, dt)`: the exact rotation above. It handles a separate field for each isochromat, and a field of 0 safely.
- `relax(M, t, P)`: the exact relaxation above.
- `grad_lobe(M, z, area)`: a gradient lobe. A spin at position $z$ gains phase $\varphi = -\gamma \cdot \text{area} \cdot z$, and $M_z$ is unchanged.
- `hard_pulse(M, axis, angle)`: an instantaneous pulse.

**Independent check.** The rotate-then-relax steps are compared with the exact solution of the full Bloch equation.
That solution is the matrix exponential of the augmented $4\times4$ system:

```math
\frac{d}{dt}\begin{pmatrix}\mathbf M\\1\end{pmatrix}
=\begin{pmatrix}A & \mathbf c\\ 0 & 0\end{pmatrix}\begin{pmatrix}\mathbf M\\1\end{pmatrix},\quad
A=\begin{pmatrix}-1/T_2 & b_z & -b_y\\ -b_z & -1/T_2 & b_x\\ b_y & -b_x & -1/T_1\end{pmatrix},\quad
\mathbf c=\begin{pmatrix}0\\0\\M_0/T_1\end{pmatrix}.
```

| Test | Result |
|---|---|
| $\lvert\mathbf M\rvert$ conserved over 10 000 random rotations | error < $10^{-12}$ |
| Rotation alone vs `expm` | error < $10^{-12}$ |
| Rotation + relaxation vs `expm`, $\Delta t$ = 20, 10, 5 µs | error 9.3e-4, 4.7e-4, 2.3e-4; each ratio is 2.00 (first order) |
| 1000 × relax(1 ms) vs relax(1 s) | error < $10^{-12}$ |
| Gradient lobe phase over ±75 mm | error < $10^{-10}$ rad |
| Rectangular 90° pulse of 1 ms: $B_1 = \frac{\pi/2}{\gamma T_p}$ | 5.872 µT |

---

## Stage 3: Sinc pulses and slice selection

`src/pulses.py`, `experiments/stage3_profiles.py`, `tests/test_pulses.py`

**Pulse shape.** The RF envelope is a truncated sinc with $n$ zero crossings on each side of its centre. Its duration is $T_p = 2n\tau$:

```math
a(t) = \mathrm{sinc}(t/\tau) = \frac{\sin(\pi t/\tau)}{\pi t/\tau},\qquad |t| \le n\tau.
```

**Slice-select gradient.** The Fourier transform of $a(t)$ is close to a rectangle of width $1/\tau$ Hz.
Under a gradient $G$, frequency maps to position as $f = \bar\gamma G z$, where $\bar\gamma = \gamma/2\pi$.
A slice of thickness thk therefore needs:

```math
G_{90} = \frac{1/\tau}{\bar\gamma\,\mathrm{thk}} = 6.26\ \text{mT/m}.
```

**RF amplitude and slice position (`apply_rf`).**
The amplitude is set so that the on-resonance flip angle is $\theta$. The phase is modulated at $\omega_k = -\gamma G z_k$ so that the pulse is on resonance at the slice centre $z_k$:

```math
\gamma B_{1,\max} = \frac{\theta}{\sum_j a_j\,\Delta t},\qquad
b_{1}(t_j) = \gamma B_{1,\max}\,a_j\,e^{i(\omega_k t_j + \phi)}.
```

Each step rotates about $(\Re b_1, \Im b_1, \gamma G z)$ and then relaxes.
This phase-modulated form is now `method='modulated'`. Since the Stage 11a wrap-up the default is `method='frame'`, which is exact for off-centre slices (see that section).
After the pulse, a rephasing lobe with area $-G T_p/2$ removes the linear phase that builds up across the slice during the pulse.

**Small-tip approximation.** For small flip angles, the slice profile is the Fourier transform of the RF envelope:

```math
|M_{xy}(z)| \approx M_0\,\Big|\sum_j \gamma B_{1,j}\,e^{-i\gamma G z t_j}\Big|\,\Delta t.
```

| | n = 2 | n = 3 | n = 4 |
|---|---|---|---|
| $T_p$ | 3.0 ms | 4.5 ms | 6.0 ms |
| Peak $B_1$ for 90° (expected 8.67 / 7.34 / 8.24 µT) | 8.672 µT | 7.343 µT | 8.242 µT |
| 10° profile vs small-tip formula (no relaxation) | 0.82 % | 0.60 % | 0.77 % |
| FWHM of the 90° profile | 5.020 mm | 4.950 mm | 4.924 mm |
| Residual phase inside the slice after rephasing | 25° | 19° | 23–26° |
| Centroid of a slice placed at $z_k$ = +20 mm | 19.9997 mm | 19.9997 mm | 19.9998 mm |

**Notes.**
- Peak $B_1$ follows from $\int a\,dt = \tau\,\tfrac{2}{\pi}\,\mathrm{Si}(n\pi)$.
- The small-tip formula has no $T_2$ term. With relaxation on, $T_2$ decay during the pulse adds a further 1.5–3 % difference.
- Rephasing with exactly half the gradient area is only exact in the small-tip limit, so some phase remains at 90°.

![Stage 3 profiles](figures/stage3_profiles.png)

The figure compares the profiles with the small-tip prediction. At 90° the profiles have flatter tops, because $|M_{xy}|$ saturates near 90°, and they have larger sidelobes just outside the slice edges.

---

## Stage 4: Single-slice spin echo

`src/sequence.py`, `src/metrics.py`, `experiments/stage4_single_slice.py`, `experiments/stage4_g_match.py`, `tests/test_sequence.py`

**Timeline.** Times are measured from the centre of the 90° pulse:

```
90°_y (G90, centred at 0) → rephase lobe → relax → crusher → 180°_x (g·G90, centred at TE/2) → crusher → relax → echo at TE → relax until TRmin
```

**Crushers.** Equal gradient lobes on both sides of the 180° pulse dephase each voxel over a full cycle.
The model represents this with $K = 4$ copies of every position. At each crusher, copy $j$ is rotated by $2\pi j/K$, and the signal is averaged over the copies.
- The spin-echo pathway survives. The 180° pulse conjugates the first crusher phase and the second crusher adds it back, so the net phase is 0.
- The FID created by the 180° pulse itself sees only the second crusher, so it averages to zero over the copies.

**Choosing the 180° gradient.** At $g = 1$ the 180° pulse refocuses a narrower band than the 90° pulse excited, so the echo slice is too thin.
The scale $g$ is scanned from 0.30 to 1.00 and the largest $g$ is kept whose echo FWHM is still at least 95 % of the excitation FWHM $f_{90}$.
The result is cached in `results/g180.json`.

**Slice metrics** (paper Eqs. 1–4), computed over the positions with $|z - z_k| \le \mathrm{thk}/2$:

```math
S = \Big|\sum M_x + i\sum M_y\Big|,\qquad
\varphi = \arctan\frac{M_y}{|M_x|},\qquad
D = \sqrt{\big\langle(\bar\varphi - \varphi)^2\big\rangle}.
```

$S$ is the slice signal. $D$ is the RMS spread of phase across the slice, in degrees.

| n | $g_\text{opt}$ | $f_{90}$ | echo FWHM, g = 1 | echo FWHM, $g_\text{opt}$ | $S_0$ | $D_0$ (K=4) | $D_0$ (K=1, no crushers) | $S_0/S_0(n{=}3)$ | paper |
|---|---|---|---|---|---|---|---|---|---|
| 2 | 0.450 | 5.020 mm | 2.909 mm | 4.784 mm | 72.165 | 16.39° | 24.66° | 1.0023 | 0.9887 |
| 3 | 0.675 | 4.950 mm | 3.707 mm | 4.747 mm | 71.997 | 10.91° | 16.12° | 1.0000 | 1.0000 |
| 4 | 0.725 | 4.924 mm | 3.750 mm | 4.717 mm | 69.062 | 13.88° | 19.60° | 0.9592 | 0.9589 |

**Checks.**
- At the slice centre the echo equals $e^{-\mathrm{TE}/T_2}$ to within 0.25 % and lies on the $x$ axis (phase $\sim10^{-15}$°).
- Moving the slice to +10 mm changes $S$ by less than 0.015 %.
- Crushers reduce $D$ for every $n$.

**Match to the paper's ratio for n = 2.**
For n = 2, `stage4_g_match.py` looks for the $g$ that reproduces the paper's ratio $S_0(2)/S_0(3) = 771.08/779.92 = 0.9887$.
A coarse scan (step 0.025) followed by a fine scan (step 0.005) gives **g = 0.485** (ratio 0.9889). It is stored as `n2_paper_match` in `results/g180.json`.
The default rule above is unchanged.

![Stage 4 echo profiles](figures/stage4_echo.png)

**Top row:** the excitation profile, and the echo profiles at $g = 1$ and at $g_\text{opt}$.
**Bottom row:** $M_z$ after the 180° pulse alone. The lighter bands are the neighbouring slices at a 20 % gap (centres ±6 mm). The 180° pulse already reaches into them; this is where crosstalk comes from.

![Stage 4 g scan](figures/stage4_g_scan.png)

---

## Stage 5: Multislice crosstalk

`run_multislice` in `src/sequence.py`, `experiments/stage5_multislice.py`, `tests/test_multislice.py`

**Model.**
- One magnetisation state covers the whole object: ±75 mm, $\Delta z$ = 0.05 mm, $K = 4$ copies throughout. It is created once, so every slice's pulses also act on all the other slices.
- Slice centres, with slice 1 at $+z$:

```math
z_k = \Big(\tfrac{N_S+1}{2} - k\Big)\,\mathrm{thk}\,(1+\text{gap}).
```

- Each slice gets one TR<sub>min</sub> slot (one `spin_echo`), followed by an ideal spoiler that sets $M_{xy} = 0$.
- After all $N_S$ slots, $\mathbf M$ relaxes until TR. With $N_S = 13$, $13 \times 35$ ms = 455 ms = TR.
- The acquisition order can be sequential or interleaved (odd slices first, then even).

**Tests** (n = 3, $g_\text{opt}$ = 0.675):

| Test | Result |
|---|---|
| $N_S = 1$ on the large grid vs Stage 4 | identical to $10^{-10}$ |
| Gap 100 %, $N_S$ = 5 | all slices within 0.2 % of $S_0$ (no crosstalk) |
| Gap 20 %, $N_S$ = 3 | $S/S_0$ = 0.99998, 0.95594, 0.95521 |
| Same, with $\mathbf M$ reset after each slot | all within 0.002 % of $S_0$, so the loss is crosstalk |
| After a spoiled slot | $\max\lvert M_{xy}\rvert$ = 0 |

**Result** (n = 3, gap 20 %, $N_S$ = 13, sequential, first TR):

| slice | 1 | 2 | 3 | … | 7 | … | 13 |
|---|---|---|---|---|---|---|---|
| $z$ (mm) | +36 | +30 | +24 | | 0 | | −36 |
| $S/S_0$ (%) | 99.94 | 95.59 | 95.52 | | 95.47 | | 95.43 |
| $D$ (°) | 10.82 | 10.86 | 10.89 | | 10.93 | | 10.84 |

Slice 1 is excited first, on fresh magnetisation.
Every later slice loses about 4.5 % of its signal.
The 90° and 180° pulses of the slice before it, applied one TR<sub>min</sub> (35 ms) earlier, cut a notch into its near edge, and $T_1$ = 809 ms is far too long for that notch to recover in 35 ms.
The run takes about 30–40 s.

![Stage 5 Mz dents](figures/stage5_mz_dents.png)

The figure shows $M_z$ just before slices 6 and 7.
Slices already acquired are still mostly saturated, near $M_z \approx 0$.
The slice about to be acquired has a dip to about 0.8 at the edge facing the previous slice.

![Stage 5 profiles](figures/stage5_profiles.png)

**Left:** all 13 echo profiles. **Right:** slice 6 compared with the single-slice profile. The loss is on the side facing slice 5.

**Note on a stimulated echo.**
Each multislice profile has a bump of about 0.13 *just outside* its slice, on the side of the previously excited neighbour.
It is a stimulated echo. The previous slot's crushers and 180° pulse leave a crusher-phase pattern in $M_z$, and because every slot uses identical crushers, the next 180° pulse turns that pattern back into signal.
- Averaging $M_z$ over the copies before the slot removes it (0.138 → 0.0002).
- It is the same for $K$ = 4 and $K$ = 8, so it isn't caused by using only 4 copies.
- It changes $S$ by only about 0.02 %, because it lies mostly outside the slice.

It is left in the model for now.

---

## Stage 6: Acquisition order

`summarise` in `src/metrics.py`, `experiments/stage6_order.py`, `tests/test_order.py`

All results are for the first TR, with the spoiler on, $K = 4$, and $g$ taken from `results/g180.json`.

**Orders.**
- **Sequential** (1, 2, …, $N_S$): each slice comes one TR<sub>min</sub> after its $+z$ neighbour. It is damaged on one edge only, and only 35 ms has passed for that edge to recover.
- **Interleaved** (1, 3, 5, …, then 2, 4, …): the odd slices go first, while their neighbours are still untouched, so they are clean. Each even slice then has *both* neighbours already excited, so it is damaged on both edges. Those neighbours were excited several slots earlier, which gives them more time to recover.

**Summary measures** for a run with per-slice signals $S_k$:

```math
\text{mean} = \frac{\overline{S}}{S_0}\cdot 100\,\%,\qquad
\mathrm{SD} = \sqrt{\frac{1}{N_S-1}\sum_k (S_k-\overline S)^2},\qquad
\mathrm{CV} = \frac{\mathrm{SD}}{\overline S}\cdot 100\,\%.
```

The CV measures how uneven the signal is from slice to slice.

**Paper's damaged-class value.** The paper gives only the mean. Assuming the clean class is at 100 %, the mean implies a value for the damaged class:

```math
\text{damaged} = \frac{N_S\cdot\text{mean} - 100\,N_\text{clean}}{N_S - N_\text{clean}}.
```

Here $N_\text{clean} = 1$ for sequential (slice 1) and $\lceil N_S/2\rceil$ for interleaved (the odd slices).

**Tests** (n = 3, gap 20 %, $N_S$ = 5):

| Test | Result |
|---|---|
| Interleaved classes | odd 99.99 / 99.92 / 99.90 %; even 91.74 / 91.68 % |
| Where the loss is: sequential slice 3 | loss in the $+z$ half is 3.12, in the $-z$ half 0.16, so one edge only |
| Where the loss is: interleaved slice 2 | $+z$ half 2.96, $-z$ half 3.08, ratio 0.96, so both edges |
| Interleaved vs sequential | mean 96.65 % > 96.42 %, and SD 3.24 > 1.44 |

The odd slices are not quite 100 %. Each odd slice excited earlier, 12 mm away, costs about 0.03–0.05 % through the far sidelobes of the sinc pulses, so the test allows 0.2 %.

**A. n = 3**, $g$ = 0.675, gap 20 %. Clean / damaged means slice 1 / slices 2..$N_S$ for sequential, and odd / even for interleaved.

| $N_S$ | order | mean % | SD | CV % | clean % | damaged % | paper mean | paper damaged (implied) |
|---|---|---|---|---|---|---|---|---|
| 3 | sequential | 97.04 | 1.85 | 2.64 | 100.00 | 95.56 | 97.23 | 95.84 |
| 3 | interleaved | 97.11 | 3.55 | 5.08 | 99.96 | 91.41 | 97.24 | 91.72 |
| 5 | sequential | 96.42 | 1.44 | 2.07 | 99.99 | 95.52 | | |
| 5 | interleaved | 96.65 | 3.24 | 4.66 | 99.94 | 91.71 | | |
| 7 | sequential | 96.15 | 1.22 | 1.76 | 99.99 | 95.50 | | |
| 7 | interleaved | 96.54 | 3.04 | 4.37 | 99.92 | 92.03 | | |
| 13 | sequential | 95.82 | 0.89 | 1.29 | 99.94 | 95.48 | 96.10 | 95.77 |
| 13 | interleaved | 96.69 | 2.59 | 3.72 | 99.89 | 92.95 | 96.91 | 93.30 |

For n = 3 the simulation is within 0.2–0.3 percentage points of every paper value, and it reproduces the paper's central claim: interleaving gives a higher mean but a larger slice-to-slice spread.
The interleaved damaged class improves with $N_S$, from 91.4 % to 93.0 %. With more slices, an even slice's neighbours were excited longer ago and have recovered more.
All per-slice values and parameters are saved in `results/stage6_order.json`.

**B. n = 2, $N_S$ = 13.** n = 2 is much further from the paper:

| $g$ | order | mean % | CV % | paper mean | paper CV |
|---|---|---|---|---|---|
| 0.450 ($g_\text{opt}$) | sequential | 84.46 | 5.59 | 90.26 | 3.09 |
| 0.450 ($g_\text{opt}$) | interleaved | 88.50 | 14.28 | 92.73 | 8.40 |
| 0.485 (paper match) | sequential | 87.48 | 4.37 | 90.26 | 3.09 |
| 0.485 (paper match) | interleaved | 90.50 | 11.53 | 92.73 | 8.40 |

Both $g$ values lose more signal than the paper reports and have a larger CV. The ordering, interleaved above sequential in both mean and CV, matches the paper.
The n = 2 180° pulse needs a small $g$, which makes it wide: it reaches deep into the neighbouring slices (Stage 4 figure, bottom left). So n = 2 is very sensitive to $g$ and to the exact refocusing profile. This gap to the paper is not explained yet.

![Stage 6 per-slice signal](figures/stage6_per_slice.png)

Sequential: slice 1 is clean and every other slice is at about 95.5 %. Interleaved: odd slices are clean and even slices are at about 93 %.

![Stage 6 Mz interleaved](figures/stage6_mz_interleaved.png)

$M_z$ before slices 6 and 7 for interleaved order. All odd slices are already acquired, and slices 2 and 4 too. Slice 6 starts with dents on both edges, from slices 5 and 7.

![Stage 6 profiles](figures/stage6_profiles.png)

**Left:** interleaved echo profiles. The odd slices have the single-slice shape, and the even slices are cut down on both edges. **Right:** slice 6 for both orders. Sequential loses only the $+z$ edge, interleaved loses both.

## Stages 7–10: Reproducing the paper's Tables 1–4

`experiments/core_sweep.py`, `experiments/core_tables.py`, `src/results_io.py`, `tests/test_core.py`, `tests/test_metrics.py`

> **Note.** The numbers in this section come from the original sweep, which used the phase-modulated RF method. The sweep was re-run with the exact `frame` method in the Stage 11a wrap-up, and the figures below are from that re-run. The values change by at most about 0.2 pp, except the ±4π cases at a 100 % gap that were above 100 %. The current tables are in [results/core/tables.md](results/core/tables.md), and the re-run checks pass 5 of 7.

**Preparation (core behaviour unchanged).**
- The $g_{180}$ cache in `results/g180.json` is now keyed by the *pulse* settings only: $n$, $\tau$, thk, $\Delta t$, grid, $K$, window, rephase fraction, and the scan rule. Changing tissue parameters ($T_1$, $T_2$, $M_0$) no longer invalidates it.
- `sinc_pulse` takes a `window` argument. Only `'none'` is implemented so far.
- The paper's absolute values (Tables 1–4, $S_0$, $D_0$) are stored in `results/paper_tables.json`, and every normalised value is computed from them in code.
- One paper cell is excluded: n = 4, sequential, $N_S$ = 5. It is identical to the interleaved cell in both Tables 1 and 2, which is likely a copy error.

**Sweep.** There are 33 runs: three single-slice baselines, then n ∈ {2, 3, 4} × $N_S$ ∈ {3, 5, 7, 13} × both orders at a 20 % gap, plus n × order at $N_S$ = 13 with a 100 % gap. All runs are first pass, spoiler on, $K$ = 4, $g = g_\text{opt}$.
- Each run is saved to `results/core/runs/<key>.json` with its per-slice $S$ and $D$, its own baseline $S_0$ and $D_0$, all parameters, the git commit and the runtime.
- Echo profiles of the $N_S$ = 13 runs are saved to `results/core/profiles/`.
- The sweep can be resumed: finished runs are skipped. It takes 572 s in total.
- `core_tables.py` only reads these results. It writes [results/core/tables.md](results/core/tables.md), which has the full side-by-side tables.

**Two-level check (guide §8.2).** On the first pass, the slices fall into a clean class and a damaged class. With $N_c$ clean slices at value $c$ and $N_d$ damaged slices at value $d$, the sample SD follows from the class means alone:

```math
\mathrm{SD} = |c-d|\,\sqrt{\frac{N_c N_d}{N_S(N_S-1)}}.
```

- **Our data:** this predicts the actual SD to within 0.1 %.
- **The paper's Table 1:** taking the clean class as $S_0$ and the damaged class as implied by the mean, it predicts the reported SD to within 0–5 % for n = 2 and 3, and 6–9 % for n = 4. The excluded cell is off by −56 %, which supports the copy-error explanation.

**Improvement (guide §9.6).** The improvement of one pulse over another, in percentage points, is

```math
\Delta = 100\,\left(\frac{S}{S_0}\Big|_\text{best} - \frac{S}{S_0}\Big|_\text{other}\right).
```

For dispersion, lower is better, so the improvement uses $D/D_0$ of the other pulse minus $D/D_0$ of the best.
Applied to the paper's own numbers, the formula gives the reported 5.83 for signal vs ±2π. It gives 1.16 vs the reported 1.04 for signal vs ±4π, and 22.50 / 19.32 vs the reported 22.86 / 20.00 for dispersion.

**Signal, $N_S$ = 13, gap 20 %** (mean % of $S_0$ / CV %). The full tables for every $N_S$ are in `results/core/tables.md`.

| pulse | order | mean ours | mean paper | CV ours | CV paper | $S_0/S_0(\pm3\pi)$ ours | paper |
|---|---|---|---|---|---|---|---|
| ±2π | interleaved | 88.50 | 92.73 | 14.28 | 8.40 | 1.0023 | 0.9887 |
| ±2π | sequential | 84.46 | 90.26 | 5.59 | 3.09 | | |
| ±3π | interleaved | 96.69 | 96.91 | 3.72 | 3.53 | 1.0000 | 1.0000 |
| ±3π | sequential | 95.82 | 96.10 | 1.29 | 1.24 | | |
| ±4π | interleaved | 95.27 | 95.93 | 5.58 | 4.47 | 0.9592 | 0.9589 |
| ±4π | sequential | 94.02 | 94.94 | 1.97 | 1.47 | | |

**How close we get:**
- **±3π** matches the paper in every cell: within 0.3 percentage points for the mean and 0.25 for the CV.
- **±4π** loses about 1 percentage point more than the paper and has a somewhat larger CV.
- **±2π** loses 4–6 percentage points more than the paper, even at a 100 % gap (97.2–97.8 % vs 99.4–99.5 %). Our ±2π 180° pulse uses a small $g$ (0.45), which makes it wide, and it reaches deep into the neighbouring slices.

**Phase dispersion does not match.** Our single-slice $D_0$ is 10.9–16.4°, while the paper's is 1.8–2.5°. Our $D$ also barely changes with crosstalk ($D/D_0 \approx 0.95$–1.0), while the paper's rises to $D/D_0 \approx 1.5$–2.5.
Our $D$ is dominated by the residual phase that the excitation leaves inside the slice (19–26°, Stage 3), so crosstalk adds little on top. The paper either defines or computes $D$ differently, or uses a rephasing that leaves much less phase. This is the main open discrepancy, so the dispersion improvements do not reproduce: we get −5.4 and −0.2 against the paper's +22.9 and +20.0.

**Checks of the paper's qualitative claims** (4 of 7 pass):

| claim | result |
|---|---|
| interleaved mean > sequential mean, every n and $N_S$ | PASS (by 0.07 to 4.04 percentage points) |
| interleaved SD > sequential SD, every n and $N_S$ | PASS (ratio 1.8–2.9) |
| ±3π keeps the highest mean | PASS (all $N_S$, both orders) |
| sequential damage on the $+z$ side only, ±3π and ±4π | PASS ($+z$ loss about 20× the $-z$ loss) |
| gap 100 %: every slice within 1 % of $S_0$ | FAIL for ±2π only (minimum 94.9 %); ±3π and ±4π are ≥ 99.6 % |
| first pass: odd slices = $S_0$ and sequential slices 2..$N_S$ equal, within 0.5 % | FAIL for ±2π only (spread 0.53 %); ±3π and ±4π are ≤ 0.28 % |
| dispersion rises with $N_S$ | FAIL: our $D$ is flat (see above) |

![Signal vs NS](figures/core/fig_signal_vs_NS.png)

Lines are ours and open markers are the paper. ±3π (orange) sits on the paper's values. ±2π (blue) is well below them.

![Dispersion vs NS](figures/core/fig_dispersion_vs_NS.png)

![Gap 20 vs 100](figures/core/fig_gap.png)

![Per-slice signal](figures/core/fig_per_slice.png)

![Profiles ±2π](figures/core/fig_profiles_n2.png)
![Profiles ±3π](figures/core/fig_profiles_n3.png)
![Profiles ±4π](figures/core/fig_profiles_n4.png)

Each profile figure shows, from left to right: the single-slice profile, the interleaved overlay, the sequential overlay, and a zoom on slice 6.
For ±2π, the sequential slices lose signal on *both* edges, not only $+z$. Its wide 180° pulse reaches past the nearest neighbour.

## Stage 11a: Sensitivity tests for the two mismatches

`experiments/sens_dispersion.py`, `experiments/sens_n2.py`, `src/runner.py`; results in `results/sens/`, figures in `figures/sens/`

No default was changed. These switches were added:
- `rephase_frac`: the area of the 90° pulse's rephasing lobe, as a multiple of $G_{90}T_p$.
- `K = 1`: no crushers.
- `spoil = False`: no spoiler.
- A metrics `region` option, which sets the positions that count as "the slice":
  - `nominal` (default): $|z - z_k| \le$ thk/2;
  - `central80`: the central 80 % of the nominal slice;
  - `fwhm`: between the half-maximum edges of the slice's own echo profile;
  - `mag50`: every position with $|M_{xy}| \ge 50\,\%$ of the slice's maximum.

Every run computes its own single-slice baseline with the same switches. The runs can be resumed.
These studies use each pulse's cached $g_\text{opt}$, which was optimised at `rephase_frac` = 0.5.

### Phase dispersion

**(a) Single-slice $D_0$ (degrees, n = 3) vs rephasing area and region.** The paper's $D_0$ is 1.76°.

| rephase_frac | nominal | central80 | fwhm | mag50 |
|---|---|---|---|---|
| 0.48 | 23.31 | 18.23 | 22.17 | 22.17 |
| 0.50 (default) | 10.91 | 8.38 | 10.52 | 10.52 |
| 0.51 | 5.07 | 3.96 | 5.06 | 5.06 |
| **0.52** | **3.44** | 3.47 | **3.26** | **3.26** |
| 0.53 | 8.79 | 7.71 | 8.12 | 8.12 |
| 0.56 | 27.37 | 22.54 | 25.55 | 25.55 |

- $D_0$ depends strongly on the rephasing area and is lowest between 0.51 and 0.52, near 3°. The default of exactly half the gradient area is not optimal for a 90° sinc pulse (Stage 3).
- The region matters much less.
- At the best setting (0.52 + `fwhm`), the $D_0$ ratios for n = 2 : 3 : 4 are 2.73 : 1 : 1.28, against the paper's 1.44 : 1 : 1.25. The optimum area depends on $n$.

**(b) Sequence variants**, n = 3, comparing $D/D_0$ with the paper's 1.5–1.8:

| variant | settings | $D_0$ | mean within 0.5 pp of the paper? | $D/D_0$ at gap 20 % | $D/D_0$ at gap 100 % |
|---|---|---|---|---|---|
| A | defaults (spoiler on, $K$ = 4) | 10.9° | yes, all 6 runs | 1.00 | 0.99 |
| B | spoiler off, $K$ = 4 | 10.9° | yes | 0.98–1.04 | 0.99–1.01 |
| C | spoiler off, $K$ = 1 (the paper's Fig. 1 sequence) | 16.1° | yes | 1.13–1.40 | 1.24–1.25 |
| D | A with rephase_frac 0.52 | 3.4° | yes | 1.00 | 0.98 |

**No variant is consistent with the paper.** All of them match the paper's mean signal, but none reaches $D/D_0 > 1.4$ everywhere.
- In our model, crosstalk lowers the *magnitude* of the damaged slices (less $M_z$), but it does not change their phase. So $D$ stays at $D_0$ whenever the spoiler and crushers remove leftover transverse magnetisation.
- Only C, which has neither, lets the leftover signal of neighbouring slices change the phase, and it gives the paper's trend ($D/D_0$ rising with $N_S$), but weaker.
- Lowering $D_0$ (variant D) does not create a rise either.

The paper's $D/D_0$ of about 1.7 must therefore come from something not in our model: for example a different definition of $D$, transverse coherences that last longer, or a different crusher scheme.

![Dispersion variants](figures/sens/dispersion_variants.png)

### ±2π (n = 2)

**(a) Scan of $g$** (variant A). The table compares the $S_0$ ratio to n = 3 and the mean % of $S_0$ at $N_S$ = 13 with the paper. RMS is the root-mean-square difference over the four values, in percentage points.

| g | $S_0/S_0(3)$ | int, gap 20 | seq, gap 20 | seq, gap 100 | RMS |
|---|---|---|---|---|---|
| paper | 0.9887 | 92.73 | 90.26 | 99.43 | |
| 0.450 ($g_\text{opt}$) | 1.0023 | 88.50 | 84.46 | 97.20 | 3.82 |
| 0.500 | 0.9824 | 91.33 | 88.49 | 99.30 | 1.17 |
| **0.525** | 0.9708 | 92.47 | 89.84 | 99.68 | **0.94** |
| 0.550 | 0.9581 | 93.21 | 90.79 | 99.84 | 1.58 |

**Best $g$ for n = 2 is 0.525** (RMS 0.94 percentage points). With it, the three multislice means are within 0.4 percentage points of the paper.
So the paper's ±2π results are consistent with a 180° gradient about 17 % stronger than our 95 %-FWHM rule picks. The ±2π mismatch comes from how $g$ is chosen, not from the crosstalk physics.

![n = 2 g scan](figures/sens/n2_g_scan.png)

**(b) Why slice 6 also loses on its $-z$ side** (sequential, $N_S$ = 13, gap 20 %, $g$ = 0.45). The table gives the mean change in $M_z$ over each half of slice 6, caused by each earlier slot:

| slot | slice 6, $+z$ half | slice 6, $-z$ half |
|---|---|---|
| 1–4 | −0.000 to −0.004 | −0.000 to −0.003 |
| 5 (the neighbour) | **−0.214** | **−0.162** |
| slice 5, 90° only | −0.004 | −0.000 |
| slice 5, 180° only | −0.210 | −0.160 |

Almost all of the damage comes from slice 5's **180°** pulse.
At $g$ = 0.45 the 180° slice is about $5/0.45 \approx 11$ mm wide, with broad transitions. It reaches across *all* of slice 6, including its far ($-z$) half, which is 8.5 mm from slice 5's centre.
So the $-z$ loss comes from the wide refocusing pulse of the previous slice, not from slice 7, which hasn't been acquired yet. With ±3π and ±4π the 180° pulse is narrower ($g$ = 0.675 and 0.725), and the damage stays on the $+z$ side.

![n = 2 Mz before slice 6](figures/sens/n2_mz_before_slice6.png)

### ±4π at gap 100 %: values above 100 %

Under A, the per-slice $S/S_0$ reaches **100.47 %**, at the outermost slices (±60 mm).
This is a **time-discretisation error**, not physics. A single slice at 60 mm gives 100.47 % of the slice at 0 mm with $\Delta t$ = 5 µs, and 100.12 % with $\Delta t$ = 2.5 µs. The error falls by a factor of 3.85 when $\Delta t$ is halved, as expected for an error proportional to $\Delta t^2$.
At large offsets the RF phase advances quickly, by up to about 0.5 rad per step at 60 mm.

Removing the crushers and spoiler (C) does **not** remove the values above 100 %. It makes them larger: $S/S_0$ swings periodically between 90 % and 106 %, even for slice 1, which comes first.
Without crushers, the 180° pulse's own FID adds to the echo, and their relative phase depends on the slice position.

## Stage 11a wrap-up: exact slice-offset RF and one $g$ rule for all pulses

`apply_rf(..., method)` in `src/bloch.py`, `tests/test_rf_frame.py`, `experiments/rule_scan.py`, `experiments/core_sweep.py --set paper_fit`

### Exact slice-offset RF (`method='frame'`, the new default)

The old method (now `method='modulated'`) modulates the RF phase at $\omega_k = -\gamma G z_k$ in the base rotating frame. Far from the centre, the phase advances by a large step each $\Delta t$, which creates the $\Delta t^2$ error found in Stage 11a.

The new method simulates the pulse in a frame that co-rotates with the spins at $z_k$. Let this frame coincide with the base frame at the start of the pulse, $t_0 = -T_p/2$. Then

```math
\varphi_\text{base}(t) = \varphi_\text{frame}(t) + \omega_k\,(t - t_0).
```

From this relation:
- The RF has the constant phase $\phi_0 + \omega_k t_0$ in this frame, so only the real envelope is sampled.
- A spin at $z$ precesses at $-\gamma G (z - z_k)$, so the field along $z$ is $b_z = \gamma G (z - z_k)$.
- At the end, one rotation about $z$ adds the phase $\omega_k T_p = -\gamma G z_k T_p$, which is the phase the spins at $z_k$ would have gained in the base frame.

Relaxation commutes with rotations about $z$, so it can be applied in the co-rotating frame.

**Test results:**
- The frame method at $\Delta t$ = 5 µs agrees with a converged modulated reference to within 3–5e-5, for n = 2, 3, 4 and $z_k$ = 0, 30, 60 mm.
- The reference has to use 0.25 µs. At 60 mm, the modulated method at 1 µs is itself still off by 6.6e-4, and its error falls about 4× per halving of $\Delta t$.
- A slice at 60 mm now has $S/S_0$ = 100.0000 %.

**Core sweep re-run with the frame method.** The values change by at most 0.1 percentage point, except at a 100 % gap and for n = 4:

| | before (modulated) | now (frame) | paper |
|---|---|---|---|
| ±4π gap 100 % mean, int / seq | 100.06 / 100.03 | 99.87 / 99.85 | 99.70 / 99.68 |
| ±4π gap 100 % CV, int / seq | 0.23 / 0.20 | 0.11 / 0.05 | 0.21 / 0.20 |
| ±3π gap 100 % mean, int / seq | 99.81 / 99.78 | 99.87 / 99.85 | 99.91 / 99.89 |
| ±2π gap 100 % mean, int / seq | 97.80 / 97.20 | 97.62 / 97.01 | 99.51 / 99.43 |
| ±4π gap 20 % CV, int / seq ($N_S$ 13) | 5.58 / 1.97 | 5.58 / 1.94 | 4.47 / 1.47 |

- The values above 100 % are gone.
- The ±4π CV at a 20 % gap is unchanged. Its excess over the paper is not a discretisation effect.
- The first-pass check now passes for all pulses, so 5 of the 7 checks pass (the gap-100 % ±2π check and the dispersion check still fail).
- The numbers in the Stages 7–10 section above come from the original sweep. The current values are in [results/core/tables.md](results/core/tables.md).

### One $g$ rule for all pulses

The rule picks the largest $g$ whose echo FWHM is at least frac × $f_{90}$. The scan uses a 0.025 step in $g$, refined to 0.005 near the threshold.
For each value of frac, the nine $N_S$ = 13 means (n = 2, 3, 4 × interleaved gap 20 %, sequential gap 20 %, sequential gap 100 %) are compared with the paper:

| frac | $g_2$ | $g_3$ | $g_4$ | RMS vs paper (pp) |
|---|---|---|---|---|
| 0.90 | 0.560 | 0.790 | 0.830 | 1.63 |
| 0.91 | 0.540 | 0.770 | 0.815 | 1.35 |
| 0.92 | 0.525 | 0.755 | 0.800 | 1.09 |
| **0.93** | **0.500** | **0.735** | **0.780** | **1.04** |
| 0.94 | 0.480 | 0.715 | 0.765 | 1.46 |
| 0.95 | 0.455 | 0.695 | 0.740 | 2.35 |

The best single rule is **frac = 0.93**. Its $g$ values are stored as `paper_fit_rule` in `results/g180.json`; $g_\text{opt}$ is unchanged.
No single fraction fits every pulse. ±2π prefers about 0.92, while ±3π and ±4π prefer 0.94–0.95.

**$N_S$ = 13 with the paper-fit $g$** (mean % of $S_0$; the full table is in `tables.md`):

| n | order, gap | default $g$ | paper-fit $g$ | paper |
|---|---|---|---|---|
| 2 | int, 20 % | 88.44 | 91.25 | 92.73 |
| 2 | seq, 20 % | 84.40 | 88.42 | 90.26 |
| 2 | seq, 100 % | 97.01 | 99.09 | 99.43 |
| 3 | int, 20 % | 96.70 | 97.20 | 96.91 |
| 3 | seq, 20 % | 95.83 | 96.48 | 96.10 |
| 4 | int, 20 % | 95.19 | 97.18 | 95.93 |
| 4 | seq, 20 % | 93.94 | 96.45 | 94.94 |

With the paper-fit rule, ±2π gets within about 2 percentage points of the paper, but ±3π and ±4π move above the paper's values.
The default rule fits ±3π and ±4π better. A fit per pulse, such as $g$ = 0.525 for ±2π from Stage 11a, fits better than any single rule.

## Stage 11b: Extensions: steady state (E5) and T1 sweep (E6)

`src/ext.py`, `experiments/ext_steady_state.py`, `experiments/ext_t1_sweep.py`; runs in `results/ext/runs/` (resumable), figures in `figures/ext/`.

All defaults are unchanged: $g = g_\text{opt}$, frame RF, spoiler on, K = 4.

`run_multislice` repeats the NS-slot loop for $n_\text{TR}$ TRs on the same magnetisation, and every TR's per-slice $S$ and $D$ are saved.
Each multislice run has its own single-slice baseline with the same $n_\text{TR}$ and the same T1. TR $i$ is normalised to the baseline's $S_0$ at TR $i$.
This matters because the single slice is not fully relaxed either. With the spoiler and the spin echo's 180°, its own $M_z$ settles at about

```math
M_{z,\text{ss}} \approx M_0\left(1 - 2e^{-(TR - TE/2)/T_1} + e^{-TR/T_1}\right),
```

which is about 40 % of $M_0$ for T1 = 809 ms and TR = 455 ms. The simulated $S_0$ at TR 6 is 40.9 % of TR 1 for ±3π.
As a check, TR 1 of every E5 run equals the corresponding run in `results/core` exactly (difference 0).

### E5: steady state (n = 2, 3, 4; NS 13; gap 20 %; $n_\text{TR}$ = 6)

![steady-state per-slice](figures/ext/fig_ss_per_slice_n3.png)
![class means vs TR](figures/ext/fig_ss_class_vs_TR.png)

| n | order | | mean % | CV % | odd % | even % | slice 1 % | 2..13 % |
|---|---|---|---|---|---|---|---|---|
| 2 | int | first pass | 88.44 | 14.26 | 99.66 | 75.35 | | |
| 2 | int | TR 6 | 85.46 | 3.17 | 86.38 | 84.38 | | |
| 2 | seq | first pass | 84.40 | 5.55 | | | 100.00 | 83.10 |
| 2 | seq | TR 6 | 83.24 | 5.37 | | | 98.06 | 82.01 |
| 3 | int | first pass | 96.70 | 3.74 | 99.92 | 92.95 | | |
| 3 | int | TR 6 | 95.89 | 0.86 | 96.17 | 95.56 | | |
| 3 | seq | first pass | 95.83 | 1.31 | | | 100.00 | 95.48 |
| 3 | seq | TR 6 | 95.44 | 1.30 | | | 99.56 | 95.10 |
| 4 | int | first pass | 95.19 | 5.58 | 99.91 | 89.68 | | |
| 4 | int | TR 6 | 93.14 | 1.49 | 93.62 | 92.58 | | |
| 4 | seq | first pass | 93.94 | 1.94 | | | 100.00 | 93.44 |
| 4 | seq | TR 6 | 92.53 | 2.06 | | | 98.80 | 92.01 |

- **Interleaved.** In the first pass the odd slices are clean only because they come first. From TR 2 on, each odd slice's even neighbours were hit at the end of the previous TR, 7 slots (245 ms) earlier, which is the same delay the even slices see. So the two classes become almost equal: CV drops from 3.7 % to 0.9 % for ±3π and from 14.3 % to 3.2 % for ±2π.
  Only the edge slices 1 and 13, which have a single neighbour, stay higher.
- **Sequential.** Slice 1 is now hit by slice 2 from the previous TR, 12 slots earlier, so it is only slightly damaged (99.6 % for ±3π). The CV is almost unchanged.
- **Means.** Both means drop by 0.4–3 percentage points. Interleaved stays above sequential for ±2π and ±3π and is about equal to it for ±4π (93.1 vs 92.5).
- **Convergence.** The classes oscillate at TR 2–3 and settle by TR 4–5. For ±3π, $n_\text{TR}$ = 6 vs 8 changes the last-TR mean by −0.027 pp and the CV by less than 0.01 pp; the largest per-slice difference is 0.035 pp.
- **Dispersion.** D/D0 stays at 0.96–1.00.

### E6: T1 sweep (n = 3; NS 13; gap 20 %; T2 = 101 ms; g = gray-matter $g_\text{opt}$)

The damage a slice carries is the part of its neighbours' saturation that has not recovered when it is excited:

```math
\text{recovered fraction} = 1 - e^{-t/T_1}, \qquad t = \begin{cases} 35\ \text{ms} & \text{sequential (previous slice)} \\ 210,\ 245\ \text{ms} & \text{interleaved even slices (neighbours } k{+}1,\ k{-}1) \end{cases}
```

![T1 sweep](figures/ext/fig_t1_sweep.png)

| T1 (ms) | mean int | mean seq | CV int | CV seq | int even % | seq 2..13 % | $1-e^{-35/T_1}$ | $1-e^{-210/T_1}$ | $1-e^{-245/T_1}$ |
|---|---|---|---|---|---|---|---|---|---|
| 400 | 97.49 | 96.00 | 2.80 | 1.25 | 94.66 | 95.66 | 8.4 | 40.8 | 45.8 |
| 600 | 97.00 | 95.89 | 3.39 | 1.29 | 93.59 | 95.55 | 5.7 | 29.5 | 33.5 |
| 809 | 96.70 | 95.83 | 3.74 | 1.31 | 92.95 | 95.48 | 4.2 | 22.9 | 26.1 |
| 1000 | 96.53 | 95.80 | 3.94 | 1.32 | 92.58 | 95.45 | 3.4 | 18.9 | 21.7 |
| 1200 | 96.40 | 95.78 | 4.10 | 1.33 | 92.30 | 95.42 | 2.9 | 16.1 | 18.5 |
| 1400 | 96.30 | 95.76 | 4.21 | 1.33 | 92.09 | 95.41 | 2.5 | 13.9 | 16.1 |
| 1600 | 96.23 | 95.75 | 4.30 | 1.33 | 91.94 | 95.39 | 2.2 | 12.3 | 14.2 |
| 2000 | 96.13 | 95.73 | 4.43 | 1.34 | 91.71 | 95.38 | 1.7 | 10.0 | 11.5 |
| 2500 | 96.04 | 95.72 | 4.53 | 1.35 | 91.53 | 95.36 | 1.4 | 8.1 | 9.3 |
| 3000 | 95.98 | 95.71 | 4.60 | 1.35 | 91.40 | 95.35 | 1.2 | 6.8 | 7.8 |
| 3500 | 95.94 | 95.70 | 4.65 | 1.35 | 91.31 | 95.34 | 1.0 | 5.8 | 6.8 |
| 4000 | 95.91 | 95.70 | 4.69 | 1.35 | 91.24 | 95.34 | 0.9 | 5.1 | 5.9 |

- **Sequential (first pass).** The values hardly depend on T1: the damaged class goes from 95.66 % to 95.34 %. Even at T1 = 400 ms only 8 % recovers in 35 ms, so the damage is set by the pulse profiles, not by T1.
- **Interleaved (first pass).** The even class falls from 94.7 % to 91.2 % as the 210–245 ms recovery shrinks from 41–46 % to 5–6 %. The interleaved advantage over sequential shrinks from 1.5 pp to 0.2 pp, and its CV rises from 2.8 % to 4.7 %.
- **Crossing.** The two means approach each other but do not cross in 400–4000 ms, in either the first pass or the steady state. Interleaved stays at least as good.
- **Steady state** ($n_\text{TR}$ = 6; T1 = 400, 809, 2000, 4000 ms). Interleaved is still better by 0.9, 0.45, 0.2 and 0.1 pp, with CV below 1 %.
  At long T1 the steady-state single-slice signal itself becomes small ($S_0$ at TR 6 is 9.8 % of TR 1 at 4000 ms) and its $D_0$ grows (10.9° to 13.0°). Ratios there mix changes in the baseline with crosstalk, which explains the upturn at 4000 ms and the D/D0 of 0.86.

## Extension: model-based crosstalk correction with a mismatched model (Part B)

`experiments/ext_correction.py`; runs in `results/ext/correction/runs/` (resumable), summary in `results/ext/correction/summary.json`.

**New switch: `b1_scale`** (default 1.0) in `run_multislice` / `spin_echo` / `excite`. It models a transmit-field (B1+) error by multiplying the flip angle of every RF pulse (the 90 and the 180, on all slices) by the same factor.
`tests/test_b1_scale.py` (5 tests) checks that:
- `b1_scale = 1` reproduces the saved single-slice and NS 3 runs bit for bit;
- a 10 % error lowers the single-slice signal (to 94.6 % at ×0.9 and 98.8 % at ×1.1).

**Method.** Crosstalk multiplies each slice's signal by a factor that the simulation predicts. Dividing it out gives the corrected signal:

```math
r_k^\text{model} = \frac{S_k^\text{model}}{S_0^\text{model}}, \qquad
S_k^\text{corr} = \frac{S_k^\text{true}}{r_k^\text{model}}, \qquad
\text{bias} = \max_k \left|\frac{S_k^\text{corr}}{S_0^\text{true}} - 1\right|.
```

- **Model:** the defaults (T1 = 809 ms, B1 ×1, $g = g_\text{opt}$).
- **Truth:** the same simulation with one parameter changed; its own single-slice run gives $S_0^\text{true}$.
- **Cases:** NS 13, gap 20 %, first pass.
- **Matched check:** when truth = model, the correction is exact (CV after 0, bias 0).

![residual CV](figures/ext/correction_residual.png)
![worst case](figures/ext/correction_example.png)

Sorted by bias within each n:

| n | order | mismatch (truth) | CV before % | CV after % | bias % | mean % |
|---|---|---|---|---|---|---|
| 2 | int | matched | 14.26 | 0.000 | 0.00 | 100.00 |
| 2 | seq | matched | 5.55 | 0.000 | 0.00 | 100.00 |
| 2 | seq | T1 1200 ms | 5.63 | 0.067 | 0.25 | 99.78 |
| 2 | seq | T1 600 ms | 5.47 | 0.070 | 0.26 | 100.23 |
| 2 | seq | T1 2000 ms | 5.70 | 0.123 | 0.45 | 99.60 |
| 2 | seq | B1 x0.9 | 6.37 | 0.698 | 2.54 | 97.73 |
| 2 | seq | B1 x1.1 | 6.46 | 0.773 | 2.73 | 97.50 |
| 2 | int | T1 600 ms | 12.85 | 1.475 | 2.90 | 101.34 |
| 2 | int | T1 1200 ms | 15.75 | 1.552 | 2.97 | 98.63 |
| 2 | int | B1 x0.9 | 16.22 | 2.047 | 3.88 | 98.27 |
| 2 | int | B1 x1.1 | 16.50 | 2.333 | 4.48 | 97.91 |
| 2 | seq | g +0.05 (0.500) | 3.94 | 1.384 | 5.25 | 104.83 |
| 2 | int | T1 2000 ms | 17.12 | 2.982 | 5.63 | 97.40 |
| 2 | seq | g 0.525 (paper fit) | 3.43 | 1.817 | 7.00 | 106.43 |
| 2 | seq | g -0.05 (0.400) | 8.30 | 2.355 | 7.90 | 92.73 |
| 2 | int | g +0.05 (0.500) | 10.43 | 3.968 | 8.02 | 103.72 |
| 2 | int | g -0.05 (0.400) | 19.06 | 5.030 | 9.84 | 95.19 |
| 2 | int | g 0.525 (paper fit) | 8.96 | 5.483 | 11.25 | 105.22 |
| 3 | int | matched | 3.74 | 0.000 | 0.00 | 100.00 |
| 3 | seq | matched | 1.31 | 0.000 | 0.00 | 100.00 |
| 3 | seq | T1 1200 ms | 1.33 | 0.017 | 0.06 | 99.94 |
| 3 | seq | T1 600 ms | 1.29 | 0.018 | 0.07 | 100.06 |
| 3 | seq | T1 2000 ms | 1.34 | 0.032 | 0.12 | 99.90 |
| 3 | seq | g +0.05 (0.725) | 1.14 | 0.158 | 0.58 | 100.53 |
| 3 | int | T1 600 ms | 3.39 | 0.352 | 0.69 | 100.32 |
| 3 | int | T1 1200 ms | 4.10 | 0.364 | 0.70 | 99.67 |
| 3 | seq | g -0.05 (0.625) | 1.55 | 0.231 | 0.83 | 99.24 |
| 3 | int | g +0.05 (0.725) | 3.28 | 0.456 | 0.90 | 100.42 |
| 3 | int | g -0.05 (0.625) | 4.42 | 0.686 | 1.33 | 99.38 |
| 3 | int | T1 2000 ms | 4.43 | 0.693 | 1.34 | 99.38 |
| 3 | seq | B1 x0.9 | 0.83 | 0.461 | 1.69 | 101.56 |
| 3 | seq | B1 x1.1 | 2.07 | 0.731 | 2.58 | 97.62 |
| 3 | int | B1 x0.9 | 2.36 | 1.382 | 2.72 | 101.26 |
| 3 | int | B1 x1.1 | 5.91 | 2.187 | 4.16 | 98.08 |

**Verdicts** (absorbed = residual CV < 0.5 %):
- **T1 mismatch (600–2000 ms):** absorbed in sequential acquisition for both pulses (CV after ≤ 0.12 %, bias ≤ 0.45 %). For n = 3 interleaved it is absorbed at 600 and 1200 ms but not at 2000 ms (0.69 %). For n = 2 interleaved it is not absorbed (1.5–3.0 %).
  Why: sequential damage hardly depends on T1, because almost nothing recovers in 35 ms (E6). The interleaved even slices recover for 210–245 ms, so their damage scales with $e^{-t/T_1}$.
- **B1 error (×0.9, ×1.1):** not absorbed in any configuration (0.46–2.3 %; only n = 3 sequential at ×0.9 is just below 0.5 %). A flip-angle error changes both how hard the neighbours' pulses hit and the slice's own profile, so the predicted factors no longer match.
- **180-gradient mismatch ($g_\text{opt}$ ± 0.05; 0.525 for ±2π):** absorbed only for n = 3 sequential (≤ 0.23 %). Otherwise it is not absorbed, worst for n = 2 interleaved (4.0–5.5 % residual CV, up to 11 % bias), where the wide 180 band dominates the crosstalk.
- **Ranking:** the shorter ±2π pulse is far more sensitive to model errors than ±3π. For both pulses, sequential order tolerates errors much better than interleaved, because its damage is smaller and spread evenly.

### B-steady: the T1 correction in steady state

This repeats the correction for n = 3 (NS 13, gap 20 %) at $n_\text{TR}$ = 6, using last-TR values.
The model is T1 = 809 ms, the truth is T1 = 600, 1200 or 2000 ms, and every case (model and truth) has its own steady-state single-slice baseline.

| order | truth | | CV before % | CV after % | bias % | mean % |
|---|---|---|---|---|---|---|
| int | T1 600 ms | first pass | 3.39 | 0.352 | 0.69 | 100.32 |
| int | T1 600 ms | steady TR 6 | 0.79 | 0.068 | 0.38 | 100.35 |
| int | T1 1200 ms | first pass | 4.10 | 0.364 | 0.70 | 99.67 |
| int | T1 1200 ms | steady TR 6 | 0.92 | 0.063 | 0.40 | 99.65 |
| int | T1 2000 ms | first pass | 4.43 | 0.693 | 1.34 | 99.38 |
| int | T1 2000 ms | steady TR 6 | 0.92 | 0.091 | 0.67 | 99.49 |
| seq | T1 600 ms | first pass | 1.29 | 0.018 | 0.07 | 100.06 |
| seq | T1 600 ms | steady TR 6 | 1.27 | 0.038 | 0.22 | 100.20 |
| seq | T1 1200 ms | first pass | 1.33 | 0.017 | 0.06 | 99.94 |
| seq | T1 1200 ms | steady TR 6 | 1.33 | 0.037 | 0.24 | 99.80 |
| seq | T1 2000 ms | first pass | 1.34 | 0.032 | 0.12 | 99.90 |
| seq | T1 2000 ms | steady TR 6 | 1.32 | 0.069 | 0.34 | 99.76 |

**Verdict.**
- **Sequential:** T1 errors are still absorbed in steady state (residual CV ≤ 0.07 %). The bias grows from ≤ 0.12 % to ≤ 0.34 %, a nearly uniform offset of the whole set of slices.
- **Interleaved:** T1 errors are also absorbed in steady state (≤ 0.09 %), even at 2000 ms where they were not in the first pass. In steady state the odd and even classes see the same 245 ms recovery, so a T1 error shifts all slices together instead of one class.

---

## Extension: crosstalk decomposition, 90° vs 180°

`experiments/ext_decomposition.py`; runs in `results/ext/decomp/` (resumable); `tests/test_decomposition.py` (5 tests).

**New switches** (defaults reproduce the saved results exactly):
- `spin_echo(..., play_90=True, play_180=True)`: a skipped pulse keeps its slice-select gradient and its duration with relaxation (`skip_rf`). The tests check this equals playing the pulse with a 0° flip, to within 1e-9.
- `run_multislice(..., neighbour_mode='full' | '90only' | '180only', target=k)`: every slice except the target plays only its 90 or only its 180. The target always plays its full sequence.
- **Targets:** slice 7 in sequential order (6 neighbours played before it); slice 6 in interleaved order (an even slice; neighbours 5 and 7 were played 6 and 5 slots before).
- **Losses** are measured on the target, in % of the single-slice $S_0$ of the same pulse:

```math
\text{loss}_x = 100\left(1 - \frac{S_\text{target}^{(x)}}{S_0}\right), \qquad
\text{180 share} = \frac{\text{loss}_{180}}{\text{loss}_{90} + \text{loss}_{180}}, \qquad
\text{interaction} = \text{loss}_\text{full} - (\text{loss}_{90} + \text{loss}_{180}).
```

The 'full' runs match `results/core` exactly.

| n | order (target) | loss_full | loss_90 | loss_180 | 180 share | interaction |
|---|---|---|---|---|---|---|
| 2 | int (6) | 24.728 | 0.297 | 24.962 | 98.8 % | −0.531 |
| 2 | seq (7) | 16.945 | 0.192 | 17.111 | 98.9 % | −0.357 |
| 3 | int (6) | 7.072 | 0.113 | 6.994 | 98.4 % | −0.035 |
| 3 | seq (7) | 4.531 | 0.074 | 4.478 | 98.4 % | −0.021 |
| 4 | int (6) | 10.345 | 0.120 | 10.283 | 98.8 % | −0.059 |
| 4 | seq (7) | 6.579 | 0.079 | 6.535 | 98.8 % | −0.035 |

![decomposition](figures/ext/decomposition.png)
![Mz before the target](figures/ext/decomposition_mz_n3_seq.png)

- **The 180s cause almost all of the crosstalk (98–99 %).**
  - The neighbours' 90s are designed for the nominal slice width and fall off sharply. Their sidelobes cost the target only 0.07–0.3 %.
  - The 180 is played with $g < 1$, so its band is wider than the slice. The edge of the neighbour's band reaches into the target and inverts or tips part of its Mz.
  - The Mz plot (n = 3, sequential, just before slice 7) shows the dip at the target's +z edge, next to slice 6. It is the same with 180-only neighbours as with the full sequence; with 90-only neighbours Mz stays near 1 inside the target.
- **Interaction.** The two parts add up almost exactly. The small negative interaction (up to −0.5 pp for ±2π) means a little double counting: Mz that a 90 sidelobe has already tipped cannot also be inverted by the 180.
- **Consequence.** The sensitivity to $g$ in the correction study and the strong n-dependence of the crosstalk both follow from this: the crosstalk is almost entirely a property of the 180's slice profile.

---

## Extension: Hamming-windowed sinc

`experiments/ext_window.py`, `tests/test_window.py` (11 tests); runs and full tables in `results/ext/window/` ([tables.md](results/ext/window/tables.md)).

**Why.** The paper uses a plain sinc, cut off abruptly after $n$ lobes. The cut creates sidelobes (ripples) outside the slice. Multiplying by a window that fades the pulse out smoothly is a common way to reduce them:

```math
a(t) = \mathrm{sinc}(t/\tau)\,\left[0.54 + 0.46\cos\frac{2\pi t}{T_p}\right], \qquad |t| \le T_p/2.
```

**New switch: `window`** (default `'none'`) in `sinc_pulse`, `excite`, `spin_echo`, `optimise_g180` and `run_multislice`. It applies to both the 90° and the 180°. The duration, $\tau$, $G_{90}$ and the flip angles are unchanged.

**What the window does to one pulse.**
- The 90°'s sidelobes beyond 7.5 mm drop by a factor of roughly 15–30.
- The price is a wider transition band: the slice edges are less steep, most of all for ±2π.

![pulses](figures/ext/window_pulses.png)

**Which $g$?** The Hamming 180° needs its own gradient scale, and the answer depends on how it is chosen. Three choices were run:

| set | rule for $g$ | $g$ (n = 2, 3, 4) | echo FWHM (mm) |
|---|---|---|---|
| plain sinc | project rule | 0.450, 0.675, 0.725 | 4.78, 4.75, 4.72 |
| Hamming `rule` | the same rule (echo ≥ 95 % of $f_{90}$) | 0.325, 0.450, 0.525 | 5.19, 4.95, 4.85 |
| Hamming `same_g` | $g$ of the plain sinc | 0.450, 0.675, 0.725 | 4.92, 4.44, 4.44 |
| Hamming `same_width` | same echo FWHM as the plain sinc | 0.500, 0.560, 0.610 | 4.78, 4.74, 4.72 |

`same_width` is the fair comparison: both pulses give the same slice thickness.

**Result, $N_S$ = 13, gap 20 %** (mean % of $S_0$ / CV %):

| n | order | plain | Hamming `rule` | Hamming `same_g` | Hamming `same_width` | paper (plain) |
|---|---|---|---|---|---|---|
| 2 | int | 88.44 / 14.26 | 60.33 / 72.54 | 81.36 / 25.31 | 88.24 / 14.76 | 92.73 / 8.40 |
| 2 | seq | 84.40 / 5.55 | 35.06 / 55.66 | 76.32 / 9.32 | 85.11 / 5.26 | 90.26 / 3.09 |
| 3 | int | 96.70 / 3.74 | 84.89 / 19.68 | 98.66 / 1.44 | 95.60 / 5.05 | 96.91 / 3.53 |
| 3 | seq | 95.83 / 1.31 | 80.52 / 7.27 | 98.32 / 0.51 | 94.42 / 1.78 | 96.10 / 1.24 |
| 4 | int | 95.19 / 5.58 | 93.10 / 8.17 | 98.45 / 1.69 | 97.27 / 3.05 | 95.93 / 4.47 |
| 4 | seq | 93.94 / 1.94 | 91.20 / 2.90 | 98.06 / 0.60 | 96.54 / 1.08 | 94.94 / 1.47 |

![loss](figures/ext/window_loss.png)

- **At equal slice width**, Hamming helps ±4π (sequential loss 6.1 % → 3.5 %), leaves ±2π about the same, and makes ±3π slightly worse (4.2 % → 5.6 %).
- **`rule` is worse for every pulse.** The Hamming 90° is wider ($f_{90}$ = 5.09–5.44 mm), so the 95 % rule asks for a wider echo and picks a small $g$. The 180° then reaches far into the neighbours.
- **`same_g` looks best for ±3π and ±4π, but part of that gain is a thinner slice** (4.44 mm instead of 4.75 and 4.72 mm). For ±3π the single-slice signal is also 5 % lower.
- **Why lower sidelobes are not enough.** Crosstalk comes almost entirely from the neighbour's 180° (see the decomposition above). At a 20 % gap the next slice starts only 3.5 mm from the pulse centre, inside the transition band, which the window widens. The far sidelobes that it removes matter little there.
- **At a 100 % gap** the transition band no longer reaches the neighbour, and the far sidelobes are what is left. There Hamming (`same_width`) removes most of the ±2π loss (sequential 97.01 → 99.49 %); ±3π and ±4π are already above 99.7 %.

**Trade-off without any rule for $g$** ($N_S$ = 3, sequential; lower and further right is better):

![trade-off](figures/ext/window_tradeoff.png)

The curves cross, so neither pulse wins everywhere. For ±3π the default plain-sinc setting (4.75 mm) lies where the plain sinc is slightly better.

**Which of the paper's conclusions survive?**

| paper's claim (plain sinc) | with Hamming |
|---|---|
| interleaved has the higher mean, but the larger SD | yes, for every n and all three sets |
| crosstalk almost vanishes at a 100 % gap | yes for `same_g` and `same_width` (≥ 99.3 %); `rule` ±2π keeps a 3–4 % loss |
| ±3π is the best pulse | **no**: ±4π is best for `rule` and `same_width`, and about equal to ±3π for `same_g` |

![slice 7](figures/ext/window_profiles.png)

**Limits.** First pass only (no steady state), and the same window on both pulses. $G_{90}$ was not re-tuned, so the Hamming 90° slice is 3–8 % wider than the plain one.

---

## Extension: digital phantom (three tissues, B1 error, synthetic images)

`src/phantom.py`, `src/synth.py`, `experiments/ext_phantom.py`, `experiments/ext_phantom_images.py`, `tests/test_phantom.py` (11 tests), `tests/test_synth.py` (7 tests).
Settings: n = 3, $g$ = 0.675, $N_S$ = 13, gap 20 %, both orders.

**Question.** Does a crosstalk correction made for gray matter still work in other tissues, and when B1 is wrong?

**Model.** Each pixel column along $z$ holds one tissue and one B1 scale. Columns do not interact, so one simulated column per tissue and B1 level is enough.
`run_multislice(..., columns=[...])` runs several columns in one call. Without `columns` it behaves as before.

| tissue | T1 / T2 (ms) | source |
|---|---|---|
| CSF | 4300 / 2000 | Hopkins et al. 1986, [doi 10.1002/mrm.1910030214](https://doi.org/10.1002/mrm.1910030214) (abstract only; T2 was measured at 6.25 and 25.4 MHz, so its use at 1 T is an extrapolation) |
| gray matter | 809 / 101 | Sakai et al. 2006 (the reproduced paper) |
| white matter | 680 / 92 | Bottomley et al. 1984, [doi 10.1118/1.595535](https://doi.org/10.1118/1.595535), as quoted in O'Reilly & Webb 2022, [doi 10.1002/mrm.29009](https://doi.org/10.1002/mrm.29009) |

**Measures.** $S_0$ is the single-slice signal of the same tissue, B1 and TR number. Every tissue is corrected with the gray-matter, B1 = 1 factors of the same order and TR:

```math
r_k = \left(\frac{S_k}{S_0}\right)_{\text{gray, } B_1 = 1}, \qquad \text{residual}_k = \frac{S_k / r_k}{S_0} - 1.
```

**Settling.** The proposal's 6 TRs are enough for gray and white matter ($S_0$ within 0.11 % of TR 20 at B1 = 1), but not for CSF (8 % off).
CSF therefore ran for 20 TRs, and for 40 TRs at the two lowest B1 levels.

### Verdicts

The limits were set in the proposal, before the runs, and were not changed.

| | hypothesis | verdict | evidence |
|---|---|---|---|
| H1 | First-pass interleaved odd/even gap is largest in CSF and smallest in white matter; sequential slices 2–13 stay within 0.2 pp | **confirmed** | gap 8.04 (CSF), 6.96 (gray), 6.66 pp (white); sequential range ≤ 0.14 pp |
| H2 | Odd/even difference below about 0.5 pp at TR 6 | **not confirmed as written** | gray 0.61, white 0.58 pp; CSF 0.07 pp but not settled (0.82 at TR 20). Without the end slices 1 and 13 the settled difference is ≤ 0.02 pp |
| H3 | Residual CV above 0.5 % in CSF and white matter for the interleaved first pass, below 0.5 % for sequential and steady state | **not confirmed as written** | interleaved first pass: CSF 0.60 %, white only 0.17 %. CSF at TR 6: 0.61 / 0.63 % (not settled); at TR 20: 0.27 / 0.20 %. All other cases ≤ 0.09 % |
| H4 | The residual follows B1 in every order and pass | **confirmed** | mean residual falls monotonically with B1 in all 12 cases, $r$ = −0.96 to −0.99 |

### Part A: three tissues, B1 = 1

| first pass | CSF | gray | white |
|---|---|---|---|
| interleaved, odd slices (% of $S_0$) | 99.98 | 99.92 | 99.91 |
| interleaved, even slices (% of $S_0$) | 91.94 | 92.95 | 93.25 |
| sequential, all slices (% of $S_0$) | 96.09 | 95.83 | 95.82 |

- **Why tissue matters in interleaved order:** the damage of an even slice recovers for 210–245 ms, which helps short-T1 tissue more. In sequential order only 35 ms pass, so tissue hardly matters.
- **End slices:** slices 1 and 13 have one neighbour each and are both odd, which keeps the odd mean higher in steady state.
- **A low CV is not the same as a correct signal:** settled CSF is even across slices but stays 1.4 % (interleaved) or 1.0 % (sequential) too dark after the correction.

![per slice](figures/ext/phantom/P3_per_slice.png)
![residual](figures/ext/phantom/P4_residual.png)

### Part B: B1 scale 0.85–1.15

Residual of slice 6 in interleaved order (%):

| | B1 0.85 | B1 1.00 | B1 1.15 |
|---|---|---|---|
| first pass: CSF / gray / white | +3.3 / +3.6 / +3.7 | −1.1 / 0 / +0.3 | −9.5 / −6.8 / −6.1 |
| settled: CSF / gray / white | +1.3 / +2.2 / +2.3 | −1.5 / 0 / +0.2 | −9.4 / −5.3 / −4.8 |

- A higher B1 makes the neighbours' pulses disturb more of the slice than the model assumes, so the corrected slice stays too dark. A lower B1 does the opposite.
- Slices without crosstalk (slice 1, and the interleaved odd slices, on the first pass) stay within 0.1 % at every B1.
- $S_0$ has the same B1 as the slice, so the direct effect of B1 on brightness is not part of the residual.

![residual against B1](figures/ext/phantom/P5b_residual_vs_b1.png)

### Part C: synthetic images built from the 1D crosstalk model

Each pixel of one BrainWeb plane ($z$ = +18 mm) takes the simulated signal of its tissue. These are not simulated acquisitions.

![first pass](figures/ext/phantom/synthetic/C1_first_pass.png)
![correction](figures/ext/phantom/synthetic/C4_corrected.png)
![B1 error](figures/ext/phantom/synthetic/C5_b1_residual.png)

**Getting the anatomy.** The BrainWeb file is not in the repository. To rebuild the images:
1. Open the [BrainWeb normal brain page](https://brainweb.bic.mni.mcgill.ca/anatomic_normal.html) and choose Download for the *Discrete Model*.
2. Choose format *raw byte (unsigned)* and compression *none*.
3. Save the file as `data/brainweb/phantom_1.0mm_normal_crisp.rawb` (7 109 137 bytes).

Without the file, the script draws an ellipse phantom and says so in the figure titles.
Labels used: 1 = CSF, 2 = gray matter, 3 = white matter; everything else has no signal.
BrainWeb asks users to cite Cocosco et al. 1997 (NeuroImage 5(4), part 2/4, S425), Kwan et al. 1999 (IEEE Trans Med Imaging 18(11):1085–97) and Kwan et al. 1996 (VBC'96, LNCS 1131, 135–140).

**Limits.**
- The model is 1D: tissue is uniform along $z$, and every slice shows the same anatomy.
- Proton density is 1 for every tissue, spoiling is ideal, and CSF does not flow.
- The images have no readout, noise or blurring (`synth_images` can add noise and a k-space cut; both are off).
- B1 varies linearly from left to right, which is simpler than a real B1 map.
- A full 3D simulation (e.g. KomaMRI) is future work.

---

## Test summary

`pytest -v -s tests`: 112 tests.
- `test_bloch.py`: 7 tests
- `test_pulses.py`: 14 tests
- `test_sequence.py`: 18 tests
- `test_multislice.py`: 5 tests
- `test_order.py`: 3 tests
- `test_metrics.py`: 2 tests
- `test_core.py`: 12 tests
- `test_rf_frame.py`: 12 tests
- `test_b1_scale.py`: 5 tests
- `test_decomposition.py`: 5 tests
- `test_window.py`: 11 tests
- `test_phantom.py`: 11 tests
- `test_synth.py`: 7 tests

The tests that compare with saved runs bit for bit (in `test_b1_scale.py` and `test_decomposition.py`) can fail on a different machine through rounding (relative difference about 4e-16).
