# test/

Validation scripts for `microclimfPara`. There are three independent tracks —
run whichever one answers the question you actually have.

- **Track 1** — does this fork match the original `microclimf`? (`01`, `02`)
- **Track 2** — snow ground-temperature smoothing correctness. (`03`–`05`)
- **Track 3** — runaway below-canopy air temperature: the problem, its causes (in
  *both* the original and this fork), the physics changes that fix it, and a regression
  test. (`06`) — see the section at the end of this file.

> **Note on Track 1.** Track 1 compares against the *original* package. The Track 3 changes
> deliberately make this fork differ from the original wherever the original produced
> unphysical air temperatures (above-ground requests under light wind), so expect Track 1
> differences there.

## Track 1: does this fork match the original microclimf?

This is what most people want: confirmation that `microclimfPara`'s output
(serial and parallel) matches `ilyamaclean/microclimf`.

1. **`01_original_vs_fork.R`** — installs the original `ilyamaclean/microclimf`,
   runs the point/grid/snow models, then installs this fork
   (`BSpen0820/microclimfPara`, from GitHub) and runs the same inputs both
   serial and parallel. Saves all three sets of `.rds` outputs to
   `Base_Results/`, `MicroPar_Ser/`, `MicroPar_Par/`.
2. **`02_compare_results.R`** — hashes every `.rds` produced by step 1 and
   compares each against the matching `Base_Results/` file (exact MD5 match,
   falling back to `all.equal(tolerance = 1e-10)`), writing
   `Validation_Results.csv`. It also breaks the comparison for `mout_nosnow`,
   `mout_snow` and `smod_snow` down **by individual output variable** (`Tz`,
   `tleaf`, `Tc`, `Tg`, ...), writing `Validation_Results_byvariable.csv` —
   useful for seeing exactly which variables differ from the original and by
   how much, rather than a single pass/fail for the whole object.

Both scripts expect to be run **from the `test/` directory** (they read/write
`Base_Results/`, `MicroPar_Ser/`, `MicroPar_Par/` relative to the working
directory):

```r
setwd("test")
source("01_original_vs_fork.R")
source("02_compare_results.R")
```

`01_original_vs_fork.R` installs microclimfPara from GitHub, not the local
working copy — it validates whatever's currently pushed, not uncommitted
local changes.

Pre-generated `Validation_Results.csv` and `Validation_Results_byvariable.csv`
are checked into this directory so you can see the outcome without running
either script yourself. Re-run both scripts and overwrite them if you want to
confirm the comparison against the current `main`.

### Why some values differ from the original

`Validation_Results_byvariable.csv` reports, per variable, the mean/median/
max absolute difference plus a **median** relative difference (`median_rel_diff_pct`
— median, not mean, because a mean is dominated by the rare near-zero-value
cells where any relative-difference metric blows up; see the comment above
`compare_variable()` in `02_compare_results.R`).

It shows the no-snow grid variables (`mout_nosnow`) matching the original
closely — `soilm` is an exact match, `Rdirdown` has the largest mean absolute
difference (1.56 W/m², max ~1009 W/m², see below) but its median relative
difference is still 0%, meaning most cells/hours are essentially unaffected.
The snow-covered variables (`mout_snow`, `smod_snow`) diverge more and more
broadly — including variables (wind speed, all four radiation components)
that aren't obviously related to ground temperature at all — though even
there the median relative difference is often 0% (`Rdirdown`, `Rdifdown`,
`Rswup`) or small (`windspeed` 2.6%, `Tz` 21%), with the larger *mean*
differences (radiation fields: 9–46 W/m², max in the hundreds) reflecting a
smaller tail of more strongly affected cells/hours rather than a uniform
shift. `tleaf`'s 50% median relative difference is the standout exception.
Three known, expected sources explain this pattern:

- **A snow-depth chunk carry-over bug, since fixed (commit `8e32e4b`,
  "Fix snow-model chunk carry-over and floating-point day classification").**
  This fork processes a full run in 5-day chunks (for memory efficiency);
  the original `microclimf` doesn't chunk at all. A copy-paste bug meant the
  carried-over ground snow depth state (`other$isnowdg`) was assigned to the
  wrong variable and immediately clobbered by the next line, so it was never
  actually updated between chunks — ground snow depth collapsed back to ~0
  at every 5-day boundary regardless of how much had actually accumulated.
  This is fixed in the validated build, but its existence is exactly why the
  divergence isn't limited to ground temperature: this model dynamically
  adjusts canopy height, wind profile, and radiation transmission as snow
  accumulates, so anything that changes the snow depth/SWE trajectory
  cascades into wind speed and every radiation component for the whole
  snow-covered grid, not just the below-ground temperature fields. Even with
  the bug fixed, this fork's chunked accumulation and the original's
  unchunked accumulation aren't guaranteed to track identically, which is
  the main reason `mout_snow`'s `windspeed`/`Rdirdown`/`Rdifdown`/`Rlwdown`/
  `Rswup`/`Rlwup` show a real tail of large-magnitude differences (mean
  absolute differences of 9–46 W/m² / 0.28 m/s, max values in the hundreds)
  from the original that the no-snow grid doesn't, even though most
  individual cells/hours still match closely.
- **The snow ground-temperature smoothing fix (see Track 2 below).** It
  deliberately changes below-ground temperature under snow cover — that's
  the whole point of the fix (it corrects a staircase artifact and an
  unblended bare-soil/snow regime switch present in the original). Shows up
  mainly in `smod_snow$Tc`/`Tg` and `mout_snow$Tz`.
- **Floating-point noise from parallelization.** `microclimfParallel.cpp`
  and `microclimfCpp.cpp` are separate translation units, so the compiler
  makes different inlining/register-allocation decisions for each — parallel
  output can differ from serial by up to a few ULP (~2–4×10⁻¹⁶), which is
  physically meaningless but means an exact hash match isn't guaranteed run
  to run (see CLAUDE.md, "Parallel vs serial floating-point tolerance").
  This is a separate, much smaller effect than the two sources above, and
  only affects `MicroPar_Par` vs. `MicroPar_Ser`, not the comparison against
  `Base_Results`.

### Is the largest `max_abs_diff` a bug in this fork?

No — investigated case by case (2026-09-22), the largest outliers are
confirmed bugs in the **original** `microclimf`, already fixed in this fork.
`microclimfPara`'s values are the physically reasonable ones:

- **Radiation/temperature (`mout_nosnow`/`mout_snow`, up to `Tz` 21–56 degC,
  `tleaf` 34–51 degC, `relhum` 59–67 pts, radiation fields up to ~1009–1352
  W/m²).** At the worst `mout_nosnow$Tz` cell/hour (2017-10-06 07:00,
  near sunrise), total incoming shortwave (`swdown`) was only 62.5 W/m², yet
  the *original* reports `Rdirdown` (direct beam alone) of 743–816 W/m² —
  over 12x the total energy that arrived, which violates energy conservation
  and is not physically possible. `microclimfPara` correctly reports
  `Rdirdown = 0` there (the already-documented near-horizon
  `cos(zenith) < 0.065` amplification bug — see "Direct-beam radiation fix"
  in `CLAUDE.md`), and its `Tz` of ~9.49 degC sits almost exactly on the raw
  ambient air temperature for that hour (9.448 degC) — exactly what's
  expected right after sunrise with genuinely weak sun. The affected cells
  cluster in one interior patch of the terrain (rows 2–13, columns 27–34 of
  the 50x50 grid — not the domain edge), consistent with a slope/aspect/
  horizon-shading combination that's more prone to the near-horizon
  division-by-~0 that causes the bug.
- **Snow ground temperature (`smod_snow$Tg` up to 76 degC, `Tc` up to
  14 degC, `totalSWE`/`groundsnowdepth`).** At the worst `Tg` cell/hour
  (2017-05-24 noon, full sun), the *original*'s `groundsnowdepth` reads
  exactly `0.0000` while its own `totalSWE` still shows ~5.4 units of snow
  water equivalent at the same timestep — an internal contradiction, since
  `groundsnowdepth` and `totalSWE` are tracked as independent state in the
  snow model and can drift apart. That triggers a spurious full bare-ground
  regime switch, and the *original*'s ground temperature spikes to a
  physically implausible 76 degC in bright May sun before decaying back
  over several hours. `microclimfPara`'s depth-proportional regime blending
  (commit `c070816`, "Fix snow-covered below-ground staircase and unblended
  regime switch") avoids this; its `Tg` stays a sane, flat `0.000` degC
  throughout.

**How rare is this?** Out of 20,778,720 compared `mout_nosnow$Tz` cell-hours:

| Percentile | Abs. difference |
|---|---|
| 50% (median) | ~0 (machine precision) |
| 90% | 0.000005 degC |
| 99% | 0.0003 degC |
| 99.9% | 0.03 degC |
| 99.99% | 0.81 degC |
| 99.999% | 5.7 degC |
| 100% (max) | 21.2 degC |

Only 70 of those 20,778,720 cell-hours (0.00034%) differ by more than 10
degC, all tied to the same near-horizon radiation bug. 99.99% of the grid
agrees with the original to within a degree.

`Validation_Results_byvariable.csv`'s `note` column flags every variable
row where a specific cause has been investigated and confirmed, so the raw
`max_abs_diff`/`mean_abs_diff` numbers aren't read in isolation.

## Track 2: snow ground-temperature smoothing correctness

### The problem

`belowpointsnow()` computes below-ground temperature under snow cover using
a smoothed proxy of snow-surface temperature (`Tzd`) at the query depth. The
original implementation built `Tzd` as a **day-block-constant mean** — one
flat value per calendar day. Two real bugs fell out of that:

- **Daily "staircase" artifact.** Because `Tzd` was constant within a day and
  jumped to a new constant at midnight, below-ground temperature showed an
  artificial discontinuity every day boundary, confirmed against real
  station data (Grand Targhee, Tetons, WY, USA): a ~9°C staircase jump on
  Jan 8–9, 2018 that has no physical basis — the ground doesn't reset at
  midnight.
- **Unblended bare-soil/snow-covered regime switch.** The model hard-switched
  from bare-soil to snow-covered physics the instant *any* local snow
  appeared, however thin, with no allowance for thermal inertia — producing
  an unrealistic single-hour cliff (e.g. a 9°C jump at the May 23, 2018
  station snow-onset event) instead of a gradual transition.

### The fix

The snow-covered ground temperature now uses *the same* depth-dependent
trailing rolling window formula the no-snow model's own `Tbelowgroundv()`
"complete" case already uses (`n = round(-118.35 * reqhgt / meanD)`,
`manCpp(series, n)`), instead of a bespoke smoother — so below-ground
temperature is computed consistently whether or not the pixel is
snow-covered. Doing that safely required two pieces:

- **`.build_snow_Tgref()`** (`R/internal.R`) assembles a full-year, NA-free
  reference series *before* smoothing: it splices snow-surface temperature
  (`Tg`) onto snowdays/mixed-day hours and the no-snow model's own
  below-ground prediction (`moutn$Tz`) onto pure-nosnow-day hours, then fills
  any remaining gap by linear interpolation from that pixel's own nearest
  valid hours. This is what makes it safe to hand the series to `manCpp()`
  directly — it's genuinely calendar-complete, so there's no
  season-end/season-start wraparound for a circular moving-average window to
  smear (`manCpp()`'s window is circular, so an incomplete series would wrap
  into itself).
- **`snowdaymov()`** (`src/microclimfCpp.cpp`) applies that rolling window to
  the assembled `Tgref` series, then slices the smoothed result back down to
  just the requested snowdays hours.

Two edge cases surfaced during review and were fixed as part of this design:
a pixel with fewer than 2 valid hours all year can't be interpolated
(`stats::approx()` requires ≥2 points) and is blanked entirely rather than
crashing or silently passing through a single stray value; and a
`tsteps %% 24 == 0` day-alignment guard ensures a violated invariant errors
loudly instead of corrupting tail hours with `manCpp()`'s `n > 48` day-block
path.

### The scripts

Each script below is self-contained and can be run independently, in
increasing order of scope:

3. **`03_snow_tgref_build.R`** — unit checks for `.build_snow_Tgref()`:
   splicing `Tg`/`moutn$Tz` onto the right calendar days (including a
   genuine "mixed day" flagged as both a snowday and a nosnowday, which must
   use `Tg`, never `moutn$Tz`), filling isolated gaps by interpolation, and
   blanking pixels with too few valid hours to interpolate safely.
4. **`04_snow_daymov.R`** — unit checks for `snowdaymov()`: confirms its
   output matches `manCpp(Tgref, n)` directly (the same formula
   `Tbelowgroundv()` uses), sliced to the requested snowdays hours; plus the
   masked-pixel, non-positive-`meanD`, and `n >= tsteps` fallback edge cases.
5. **`05_snow_wiring_consistency.R`** — end-to-end check that this plumbing
   (steps 3 and 4, threaded through `runmicro()`'s snow path via
   `.runmicrosnow1()` → `gridmicrosnow1()`/`gridmicrosnow1Par()`) gives
   identical results serial vs. parallel, using the package's bundled
   example data.

Run these from the **package root**:

```r
devtools::load_all()
source("test/03_snow_tgref_build.R")
source("test/04_snow_daymov.R")
source("test/05_snow_wiring_consistency.R")
```

or `Rscript test/0N_....R` from the package root.

## Track 3: runaway below-canopy air temperature

**Script:** `06_hot_airtemp_regression.R` (self-contained, built from the bundled example data).
Status of the fixes described here: **validated on a crop of one site and on the bundled example**
(see "Known limitations").

### The problem

For a boreal-Alaska site (30 m grid, summer, light wind, requested height `reqhgt = 1` m) `runmicro()`
returned **1 m air temperatures up to 57 °C** while the forcing weather station never exceeded 26 °C.
Even the first hour of the run (16:00 local, 9.7 °C air) gave 41 °C in some cells. The hot cells were
short, dense canopies (1–10 m tall, plant area index 1.2–3.3) in sunny hours; tall forest and open ground were
much less affected. Leaf temperature may legitimately reach 40 °C in the sun; *air* at 1 m cannot.

The same behaviour is reproduced by `06_hot_airtemp_regression.R` on a synthetic domain built from
the bundled data (maximum 1 m air temperature 53–58 °C against a 25.7 °C forcing maximum).

### Did the fork cause it, or does it come from the original microclimf?

**It comes from the original `ilyamaclean/microclimf`; the fork did not introduce it.**
Checked directly against the upstream source (`upstream/main`, commit `60e70f6`, 2026-08-19) and by
running upstream `microclimf` 2.0.0 on the same inputs (hour-1 maximum 40.89 °C vs 40.89 °C for the fork;
overall maximum 57.01 °C vs 56.98 °C). Every defect below is present in the upstream code, and the
relevant lines predate the fork (upstream commits `e923078`, 2024-08-22, and `2c8c349`, 2026-01-12).

| # | Defect | Location | In upstream? |
|---|---|---|---|
| 1 | Solar zenith passed to `cankCpp()` in degrees (radians expected) | `TVaboveground()` | yes (line 1417) |
| 2 | Wind never scaled to the reference height | `runpointmodel()`, `R/Cppwrappers.R` | yes (line 103) |
| 3 | `surfwet` not limited to $[0, 1]$ | `TVaboveground()` | yes (line 1414) |
| 4 | Canopy source term in `TVbelow()` unbounded | `TVbelow()` | yes (line 1392) |
| 5 | Grid exchange uses a neutral profile ($\psi_h = 0$) | `windCpp()`, `TVabove()` | yes (line 1216), a design limitation |
| 6 | Neutral upward weather-height adjustment | `weatherhgtCpp()` | yes (line 906) |
| 7 | Out-of-bounds read in the circular moving average | `maCpp()` | yes (line 567) |

### Causes and how each was fixed

**Notation.** $\kappa = 0.4$ (von Kármán constant); $g = 9.81\ \mathrm{m\,s^{-2}}$; $T_k$ air temperature (K);
$d$ zero-plane displacement; $z_m$ momentum roughness length; $z_h = 0.2\,z_m$ heat roughness length;
$z_{ref}$ the point-model reference height (the taller of 2 m and the tallest canopy in the domain, e.g. 33.26 m);
$H$ sensible heat flux ($\mathrm{W\,m^{-2}}$); $L$ the Obukhov length and $\zeta = z/L$;
$g_{Ha}$ the canopy aerodynamic conductance ($\mathrm{mol\,m^{-2}\,s^{-1}}$); $u_f$ the friction velocity;
$\Lambda$ the plant area index.

**Fix 1: zenith in degrees (defect 1).** `cankCpp(zenr, x, si)` clamps the zenith angle `zenr` to $\pi/2$ and evaluates the
canopy extinction coefficient

$$k = \frac{\sqrt{x^{2} + \tan^{2}\theta_z}}{x + 1.774\,(x + 1.182)^{-0.733}},$$

where $\theta_z$ is `zenr` and $x$ the leaf-angle parameter. `TVaboveground()` passed the zenith in *degrees* (for example 60),
which is always clamped to $\pi/2$, so $\tan\theta_z \to \infty$ and $k$ saturated at its cap of 6000. The sunlit leaf area
$P_{sun} = (1 - e^{-k\Lambda})/k$ then vanished, the canopy was treated as entirely shaded, and stomatal conductance came
out about $10\times$ too small (roughly $0.03\ \mathrm{mol\,m^{-2}\,s^{-1}}$ against $g_{s,max} = 0.33$). With almost no
transpiration nearly all absorbed energy left as sensible heat ($H$ of $400$–$580\ \mathrm{W\,m^{-2}}$ for $575$–$800\ \mathrm{W\,m^{-2}}$ of
incoming shortwave) and the canopy ran 22–25 K above air. Fix: pass $\theta_z$ in radians (`zend * torad`), like every other caller
(15 other call sites already used radians).

**Fix 2: wind not scaled (defect 2).** `weatherhgtCpp(zin, uzin, zout)` scales the wind from height $z_u$ (`uzin`) to $z_{out}$ by

$$\frac{u(z_{out})}{u(z_{in})} = \frac{\ln\dfrac{z_{out} - d}{z_m}}{\ln\dfrac{z_u - d}{z_m}},$$

but `runpointmodel()` called it with $z_u = z_{out}$, so the ratio was exactly 1: the 1.5 m wind was used as the wind at the 33 m
reference height (about $1.6\times$ too small). Every other caller in `R/internal.R` passes `zref`. Fix: pass `zref` as `uzin`.

**Fix 3: `surfwet` not limited (defect 3).** The surface wetness $s = (\theta - \theta_{min})/(\theta_{max} - \theta_{min})$ goes negative
when soil moisture $\theta$ is below the soil's $\theta_{min}$ (`Smin`; for example a sensor series of 0.04–0.16 against 0.089), giving a negative
latent flux and humidity below ambient. Fix:

$$s = \min\!\left(1,\ \max\!\left(0,\ \frac{\theta - \theta_{min}}{\theta_{max} - \theta_{min}}\right)\right).$$

This is a defensive guard consistent with the package's own soil model, which already limits soil moisture to
$[\theta_{min}, \theta_{max}]$. In the test case it does not change temperature (stomata are shut at those moistures); it only affects humidity.

**Fix 4: unbounded canopy source term (defect 4), *interim*.** In `TVbelow()` the canopy source-level temperature is
$SC = S_H + F/K_c$, with $F$ the canopy sensible flux, $K_c = h/R_c$ and $R_c \propto 1/u_f$, so $SC$ diverges as $u_f \to 0$.
Air cannot be hotter than the surface that heats it, and Raupach-type far-field terms are weighted averages of source temperatures,
so $SC$ is now limited to the range spanned by the canopy-top air temperature $S_{top}$ and the canopy temperature $S_{can}$
(applied to the temperature calculation only):

$$SC \leftarrow \min\!\Big(\max\big(SC,\ \min(S_{top}, S_{can})\big),\ \max(S_{top}, S_{can})\Big), \qquad S = 29.3 \cdot 43 \cdot T .$$

**This is a physically motivated bound, not a derived formulation, and it is not standard practice** (CLM5 obtains a bounded
canopy air temperature by construction, as a conductance-weighted mean of atmosphere, ground and leaf). It is *not* a rare
backstop: ablating it changes the result in 18 % of cell-hours (daytime median 1 m air for 0.5–3 m canopy 0.3 K above the station
with the bound, 1.3 K without; at night it limits over-cooling) and, without it, the crop maximum rises from 31.6 to 35 °C with a
dry-soil input. Two reviewers also flagged a possible unit inconsistency in how `TVbelow()` weights its terms ($K_c$ in
$\mathrm{m^{2}\,s^{-1}}$ against per-unit-height $K_g$, $K_h$) that this bound may be masking. Planned replacement: a bounded
conductance-weighted in-canopy air temperature (CLM5-style). **Treat Fix 4 as interim.**

**Fix 5: stability-corrected canopy exchange with free convection (defect 5).** The grid wind model used a neutral logarithmic
profile ($\psi_h = 0$) whereas the point model (`BigLeafCpp`) iterates the Obukhov length. In sunny, light-wind hours the canopy is
strongly unstable ($L \approx -2\ \mathrm{m}$, $\zeta \approx -15$) and a neutral profile overstates the canopy-to-air temperature
difference several-fold, with no stability feedback to limit it. For every unstable cell-hour ($H > 0.1\ \mathrm{W\,m^{-2}}$)
`TVaboveground()` now iterates six times (0.5 under-relaxation on $H$, $u_f$ and $g_{Ha}$):

$$
\begin{aligned}
\ell_1 &= \ln\frac{z_{ref} - d}{z_m}, \qquad \ell_2 = \ln\frac{z_{ref} - d}{z_h}, \\[4pt]
U_0 &= \frac{u_{f,0}\,\ell_1}{\kappa}, \\[4pt]
w_* &= \left[\frac{g}{T_k}\,\frac{H}{\rho c_p}\,z_i\right]^{1/3}, \\[4pt]
U_e &= \sqrt{U_0^{2} + w_*^{2}}, \\[4pt]
u_f &= \frac{\kappa\,U_e}{\ell_1 + \Psi_m}, \\[4pt]
L &= -\,\frac{\rho c_p\,u_f^{3}\,T_k}{\kappa\,g\,H}, \\[4pt]
g_{Ha} &= \frac{\kappa \cdot 43\,u_f}{\ell_2 + \Psi_h}, \\[4pt]
\Psi_m &= \psi_m\!\left(\frac{z_m}{L}\right) - \psi_m\!\left(\frac{z_{ref} - d}{L}\right) \ \ge\ -0.9\,\ell_1, \\[4pt]
\Psi_h &= \psi_h\!\left(\frac{z_h}{L}\right) - \psi_h\!\left(\frac{z_{ref} - d}{L}\right) \ \ge\ -0.9\,\ell_2 .
\end{aligned}
$$

Here $U_0$ is the neutral effective reference wind ($u_{f,0}$ is the original neutral friction velocity, which already includes the
point-model stability factor and terrain shelter); $w_*$ is the free-convection velocity scale with
$\rho c_p = 1200\ \mathrm{J\,m^{-3}\,K^{-1}}$ and $z_i = 1000\ \mathrm{m}$; in the Obukhov length
$\rho c_p = 43\ \mathrm{mol\,m^{-3}} \times 29.3\ \mathrm{J\,mol^{-1}\,K^{-1}} = 1259.9\ \mathrm{J\,m^{-3}\,K^{-1}}$.
The integrated stability functions are those already used by the point model (`dpsimCpp`, `dpsihCpp`). For $\zeta < 0$:

$$
x = (1 - 15\zeta)^{1/4}, \qquad \psi_m(\zeta) = \ln\!\left[\left(\frac{1 + x}{2}\right)^{2}\frac{1 + x^{2}}{2}\right] - 2\arctan x + \frac{\pi}{2},
$$

$$
y = (1 - 9\zeta)^{1/2}, \qquad \psi_h(\zeta) = \ln\!\left[\left(\frac{1 + y}{2}\right)^{2}\right],
$$

and for $\zeta \ge 0$: $\psi_m = -4.7\,\zeta$ and $\psi_h = -4.7\,\zeta / 0.74$; all values are limited to $[-4, 3]$. The in-canopy wind
$u_z$ is rescaled by $u_f/u_{f,0}$. Stable and neutral hours ($H \le 0.1$) keep the original neutral $u_f$ and $g_{Ha}$.
The canopy-top and requested-height air temperature profile in `TVabove()` uses the same correction:

$$
T(z) = T_a + (T_{can} - T_a)\left[1 - \frac{N(z)}{N(z_{ref})}\right], \qquad
N(z) = \ln\frac{z - d}{z_h} + \psi_h\!\left(\frac{z_h}{L}\right) - \psi_h\!\left(\frac{z - d}{L}\right).
$$

(`TVabove(..., Lobu)` takes an optional Obukhov length; the default `NaN` keeps the neutral profile, so the snow path is unchanged.)
The free-convection term (Beljaars 1995; CLM5 technical note eq. 2.5.28–2.5.29, $\beta = 1$, $z_i = 1000\ \mathrm{m}$) is essential:
without it $u_f \to 0$ at calm wind keeps the iteration on a low-flux branch (maximum 46 °C with $z_i = 0$, 31.2 °C with
$z_i = 300\ \mathrm{m}$, 28.7 °C with $1000\ \mathrm{m}$, typical cells differing by about 0.1 K). The depth $z_i$ and $\beta$ are
choices, not fitted values.

**Fix 6: consistent upward adjustment (defect 6).** `weatherhgtCpp()` moves the forcing air from its measurement height up to
$z_{ref}$ with a neutral profile over a fixed reference surface (0.12 m, plant area index 1). With a stability-corrected *downward*
profile (Fix 5) the two steps no longer cancelled: for a reference surface everywhere the round trip (up to $z_{ref}$, back to
1.5 m) was +5.3 K (original), +3.1 K (neutral fixes) and −2.7 K (Fix 5 alone) in daytime, because the neutral upward step cooled the 33 m
reference air by 5 K when the surface was hot. `weatherhgtCpp()` now applies the same $\psi_h$, $\psi_m$ (Obukhov length from its own
reference run) for unstable hours ($T_c > T_a$, $L < 0$):

$$
T_a(z_{out}) = T_a(z_{in}) + (T_c - T_a)\left[1 - \frac{N(z_{out})}{N(z_{in})}\right] \quad \text{(humidity likewise)},
$$

$$
u(z_{out}) = u(z_{in})\,\frac{\ln\dfrac{z_{out} - d}{z_m} + \Psi_m(z_{out})}{\ln\dfrac{z_u - d}{z_m} + \Psi_m(z_u)} ,
$$

where $T_c$ is the reference-surface canopy temperature and $z_u$ the height of the wind input. `weatherhgtCpp()` is also called from
four places in `R/internal.R`, which this changes too.

**Fix 7: out-of-bounds read, nondeterminism (defect 7).** While building `06` the weather-height adjustment returned different
answers for identical input (complete results, partly or fully `NA`, or a hard crash), both within one session and across sessions, in the
original and in the fork. Cause: `maCpp()` indexed its circular window as $x[(i - j + m) \bmod m]$; when the window length $n$ is longer than the
series length $m$ (the 91-day soil-flux window on a series shorter than 91 days) $i - j + m$ is negative and C++ `%` keeps the sign, reading
before the start of the array. `weatherhgtCpp()` runs the point model with the default `yearG = TRUE` regardless of series length, so any forcing
shorter than 91 days triggered it (the 123-day site series did not). `runpointmodel()` already contains a retry loop around `weatherhgtCpp()`
(up to 6 attempts when it returns `NA`) that masks this, and if every attempt fails it falls back to *unadjusted* weather while still setting
`z_ref` to the tall reference height. Fix: index with $x[((i - j) \bmod m + m) \bmod m]$. The index is identical whenever $n \le m$, so no result
for series of 91 days or longer changes (verified: the site crop result is bit-identical before and after); only the undefined case changes.
After the fix 24 consecutive calls in 4 fresh sessions returned one identical result. (Observation, left unchanged: `weatherhgtCpp()` still uses
`yearG = TRUE` for series between 91 days and one year, whereas `runpointmodel()` uses `FALSE` for series under 8760 h.)

### Results

Site crop (21 × 21 cells × 2952 h, 1 m, model's own soil moisture). Forcing air maximum 26.4 °C:

| Configuration | Cell-hours > 30 °C | Cell-hours > 15 °C above forcing | Maximum 1 m air |
|---|---|---|---|
| Original | 19,668 | 12,697 | 56.98 °C |
| Fixes 1–4 | 1,520 | 742 | 44.58 °C |
| Fixes 1–5 | 0 | 0 | 28.68 °C |
| Fixes 1–6 (+7, no effect on this series) | 3 | 0 (148 cell-hours > 5 K) | 31.64 °C (forcing 25.7 °C that hour) |

Daytime median (shortwave > 300 W m⁻²) 1 m air minus forcing air, by canopy height (original → Fixes 1–6):
≤ 0.5 m +4.8 → +0.65 K; 0.5–3 m +13.6 → +0.3 K; 3–10 m +5.6 → −0.7 K; 10–20 m +1.9 → −1.4 K; 20–40 m −1.5 → −2.5 K.
Nights are unchanged by Fix 5 (mean change 0.00 K over 209,000 cell-hours).

Bundled example (50 × 50 × 8760 h, 5 cm, short vegetation, no snow): serial and parallel identical; Fix 5/6 inactive at
the reference height (identical output when `reqhgt = z_ref`); night mean change −0.01 K, daytime mean −1.4 K.
Snow path (480 h, `reqhgt` −0.15, 0.05, 1 m): below ground identical; above ground 2.7–3.7 % of cell-hours differ
(all snow-free hours), by at most 0.24 K (5 cm) and 2.0 K (1 m); serial/parallel identical; `03`–`05` pass.
Below ground (full-year bundled example and 20 cm in the site crop): smooth, damped and unchanged in range by
the fixes (20 cm: median daily amplitude 0.26 K, largest hour-to-hour change 0.1 K); no runaway.

### `06_hot_airtemp_regression.R`

Builds a 50 × 50 flat domain from the bundled data — tall forest (33 m, plant area index 2), dense shrub (4.5 m, 1.5) and
reference grass (0.12 m, 1) — and 30 summer days with wind scaled by 0.25 (median ≈ 1.2 m/s; the unmodified
example is windy and never triggers the defects at 1 m). Checks:

1. 1 m air minus forcing air ≤ 10 K in every zone; 2. maximum ≤ forcing maximum + 10 K; 3. minimum ≥ forcing
minimum − 10 K; 4. no cell becomes `NA`/`Inf` at only some hours; 5. wind is scaled to $z_{ref}$
(median ratio > 1.2); 6. round trip for a reference surface (|daytime bias| ≤ 5 K, target 1 K, at wind ×0.25, ×0.5, ×1);
7. requesting $z_{ref}$ returns the reference air; 8. serial equals parallel.

```
Rscript test/06_hot_airtemp_regression.R             # local working copy (devtools::load_all)
Rscript test/06_hot_airtemp_regression.R installed   # the installed package instead
```

Expected: **12/12 pass** with the fixes (reproducible); the pre-fix package fails 6–7 of 12 (maximum 53–58 °C,
wind ratio exactly 1.00). The limit of 5 K on check 6 is the size of the *original* code's error, not a claim
of accuracy; the round-trip bias with the fixes is −3.6 / −0.7 / −0.02 K at wind ×0.25 / ×0.5 / ×1 and a
warning is printed above 1 K.

### Other defects found along the way (not fixed here; also in upstream)

- **`runmicro_big()` fails whenever `tilesize` is supplied:** it uses `tme` per tile but only defines it inside the
  `if (is.na(tilesize))` branch (`Error: object 'tme' not found`). Workaround: define
  `tme <- as.POSIXlt(micropoint$weather$obs_time, tz = "UTC")` before the call.
- **`runmicro_big()` input check:** `.checkbiginputs()` requires every cell that is `NA` in `vegp`/`soilc` to be `NA` in the `dtm`,
  and `.unpack()` leaves the soil layers `rho`, `Vm`, `Vq`, `Mc` as packed rasters so `.listcrop()` then fails in `crop()`. Workaround:
  fill the `NA` cells with the layer mean (modal soil type) and pass plain `SpatRaster`s.
- **`runmicro()` below ground (`reqhgt < 0`, no snow) crashes R on a 4000 h partial year of the bundled data** (original and fork,
  also after Fix 7); a full year and the 2952 h site series run.

### Known limitations

- **Reference air.** The point model's air at $z_{ref}$ = 33 m is still about 3 K cooler than the weather station in daytime with the
  fixes (about 5 K in the original), and every grid cell is computed relative to it, so cells close to that height inherit the offset.
  Fix 6 reduced it but did not remove it.
- **Daytime cooling.** Fix 5 lowers daytime 1 m air by about 2.8 K on average compared with Fixes 1–4 alone.
- **Round trip.** Closes to 0.0 K in windy conditions and −0.5 K in the site data, but −3.6 K in light wind with strong
  sun in the synthetic test. The point model and grid use different surface/soil parameters and the point model has no
  free-convection term, so the loop closes only approximately; follow-up needed.
- **Fix 4 is interim** (see above). Free-convection constants and the treatment of stable (night) hours are choices.
- **Near-ground requests** (5 cm under a 0.3 m canopy) can still reach about 54 °C in the bundled example (55.8 °C
  originally): a separate mechanism, not addressed here.
- **Soil moisture.** Soil moisture below the model's $\theta_{min}$ shuts the stomata; a measured surface temperature at the
  station suggests the surface really is dry and hot, so the soil-type parameters, not the data, are the more likely mismatch.
- Fixes 1–7 were developed on crops (full-grid runs exceed available memory); the snow regression is a small case.
