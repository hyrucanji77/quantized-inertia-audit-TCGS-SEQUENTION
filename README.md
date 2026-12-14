# Quantized Inertia: Framework-Independent Audit and Conditional TCGS Bridge

Henry Arellano-Peña · Nuevo Estándar Biotropical NEBIOT S.A.S., Bogotá, Colombia  
<harellano@unal.edu.co>

Computational materials for two companion studies, released under CC BY 4.0.

## Version 13 · 13 December 2026

**[Read the Quantized Inertia audit (PDF, 62 pages)](papers/Quantized_Inertia_Audit_v13.pdf)**

The PDF is the current audit. The files in `manuscripts/` belong to an earlier
edition and remain unchanged. This release includes the numerical materials
for the audit and the companion study.

- [Audit inputs](inputs/) document the wide-binary sample, velocity conventions,
  redshift bins and source versions. The [reference checks](verification/Reference_checks_v13.md)
  cover the seven flagged citations and the public posterior samples.
- [The resolved α Centauri calculation](results/qi_orbit_mean.json) gives
  a norm of 0.06876 a_Q for the vector mean over an inner orbit at fixed
  outer direction. Treating AB as one body gives 0.8872 a_Q in the same
  zero-residual reduction. These are conditional predictions.
- [The four-channel demonstration](results/bridge_four_channel_design.json)
  has capacity ratio 8/36. The two three-channel designs remain controls.
  The [laboratory calculation](results/bridge_support_checks.json) distinguishes
  transverse and longitudinal response at the terrestrial operating point.

The two studies have distinct evidentiary jurisdictions. The QI audit examines
specified physical and mathematical claims independently of TCGS–SEQUENTION.
The companion develops a conditional finite inertial bridge within that
framework. The simulations test declared finite statistical constructions; their
success does not establish a physical inertial mechanism or the governing source
architecture.

## Contents

The additional V13 checks use the following programs.

- `scripts/qi_v9_checks.py` reproduces the tabulated audit calculations and the catalogue comparison.
- `scripts/qi_pair_checks.py`, `scripts/qi_grouping_checks.py` and `scripts/qi_orbit_mean.py` cover unequal masses, grouping and the resolved orbit.
- `code/bridge_field_checks.py`, `code/bridge_portfolio_checks.py` and `code/bridge_support_checks.py` cover field anisotropy, carrier counts and support acceleration.
- [Verification instructions](verification/README.md) cover the published draws, the archived three-channel experiment and the simulation benchmarks.

The original programs and outputs remain available below.

| Path | Current contents |
|---|---|
| `scripts/qi_scalar_response.py` | Two-panel comparison of the explicit kinematic and implicit realized scalar readings |
| `scripts/qi_capacitor_scaling.py` | Capacitor force-scaling figure for the stated model and coefficient convention |
| `scripts/qi_scalar_cassini_check.py` | Scalar-law identities, residual-dependent excess, conditional Cassini proxies, and numerical rounding checks |
| `code/bridge_synthetic_demo.py` | Original fully readable three-channel control with corrected V8 capacity/data metadata |
| `code/bridge_partial_local_demo.py` | Partial reconstruction, an unread bridge sector, correlated shared-sector tests, and the full local power grid |
| `code/bridge_four_channel_demo.py` | Four-channel control with frozen-range comparison capacity and independent rank-two alternatives inside those ranges |
| [`results/`](results/) | All fixed settings, seeds, maps, thresholds, per-replicate results, and uncertainty summaries |
| [`figures/`](figures/) | Five generated PDF figures; see the [figure index](figures/README.md) |
| [`verification/`](verification/) | Numerical checks, original generating-code provenance, and the separate four-channel rerun |
| [`CHANGELOG.md`](CHANGELOG.md) | Current computational changes followed by preserved historical release entries |

## Bridge comparison and capacity

For frozen channel maps, let `r_in,chi` and `r_out,chi` denote their ranks.
The independent comparison model permits each readable channel kernel to vary
independently inside those same frozen ranges. Its dimension is

```text
D_ind = sum_chi r_in,chi * r_out,chi.
```

This is the denominator of the declared capacity ratio. The raw physical-kernel
count `sum_chi p_chi*q_chi` is diagnostic only. Range restrictions already supplied
by map calibration are not counted as compression supplied by the common bridge.

| Design | Visible common rank-two dimension | Conditional independent dimension | Capacity ratio | Decision at `rho_max = 0.25` |
|---|---:|---:|---:|---|
| Three fully readable channels | 8 | 27 | 0.29630 | Fails the capacity gate |
| Three partially readable channels | 16 | 27 | 0.59259 | Fails the capacity gate |
| Four fully readable channels | 8 | 36 | 0.22222 | Passes the capacity gate |

The declared independent comparison has no additional per-channel rank bound, so
the ratio measures the combined common-bridge and low-rank restrictions. Against
independent rank-two readable blocks, the four-channel denominator is instead
`4*8 = 32`, giving `8/32 = 0.25`. Sharing alone meets the declared ceiling exactly;
the comparison with unrestricted readable blocks supplies the additional margin.

With known rank-three output maps and independently known isotropic noise, the
three-channel control has 270 informative scalar calibration responses out of
540 recorded output coordinates. The four-channel control has 360 out of 720.
Their parameter-to-informative-data ratios are `8/270 = 0.02963` and
`8/360 = 0.02222`. These are observation counts, not design-matrix or
Fisher-information ranks. The four-channel specification fixes `eta_max = 0.1`.

The near-saturated examples use full physical map ranks, so conditional and raw
independent dimensions coincide at 200. The 18-dimensional construction has
visible dimension 196 and kernel dimension 128, giving `196/200 = 0.98`; the
14-dimensional comparison has visible dimension 164 and gives `164/200 = 0.82`.

## Recorded numerical results and their scope

### Original three-channel control

The original Monte Carlo configuration and every per-replicate statistic are
retained. Its calibrated threshold is approximately `413.265`, its independent
null rejection rate is `128/2500 = 0.0512`, and its empirical rejection rate for
the specified independent physical-kernel alternative is `2500/2500`.

That alternative can violate the frozen channel ranges. This is an extreme
residual-exclusion control, and its successful residual behavior does not repair
its failed capacity gate. The code's historical experiment identifier records
the experiment's origin; V8 corrects the capacity/data accounting and gives the
figure a version-neutral title.

### Partial-readability experiment

Three rank-three channel pairs read sectors `{1,2,3}`, `{1,2,4}`, and `{1,2,5}` of
a six-dimensional bridge. The sixth coordinate remains unread. The full
portfolio operator has rank 19 and kernel dimension 17; the generic rank-two
family has nominal dimension 20 and visible dimension 16. A distinct rank-two
bridge with identical channel readouts is explicitly recorded.

The correlated shared-sector statistic has eight independent contrast
coordinates. Its Monte Carlo threshold is `15.3517419027`, and its independent
null rejection rate is `126/2500 = 0.0504`. The complete local grid is retained:

```text
delta = 0, 0.005, 0.010, 0.020, 0.027, 0.030,
        0.045, 0.063, 0.080, 0.100, 0.150, 0.200.
```

Each amplitude uses 2,500 replicates. Alternatives remain inside the frozen
ranges and retain rank two generically. `delta` is a relative RMS response
displacement from the fixed baseline, not distance to the entire compatible
family. At `delta = 0.10`, the empirical rejection rate is `2403/2500 = 0.9612`,
the first tested amplitude meeting the 95% planning target. This is a
grid-specific, ensemble-specific result, not a universal minimum detectable
departure. The design demonstrates partial reconstruction and local
shared-compatibility sensitivity while failing the separate capacity ceiling.

### Four-channel control

Each physical channel has six input and six output coordinates. Fixed rank-three
maps read a common `3 x 3` bridge with singular values `(1, 0.5, 0)`. Each channel
receives 30 calibration and 20 held-out standard-normal probes, with independent
Gaussian output noise of known standard deviation `0.03`. The common estimator
is pooled unconstrained least squares followed by rank-two SVD truncation; it is
not asserted to be the rank-constrained maximum-likelihood estimator.

The alternative uses independently oriented rank-two readable blocks. Every
block remains inside its channel's frozen ranges, has squared Frobenius norm
`1.25`, and is fixed across the replicate's calibration and held-out samples.
The threshold, null evaluation, and alternative evaluation each use 2,500
replicates.

| Quantity | Recorded value |
|---|---:|
| Calibrated 95th-percentile threshold | 537.750510 |
| Null rejections | 118 / 2500 |
| Empirical false-rejection rate | 0.0472 |
| Pointwise Wilson 95% interval | [0.03956, 0.05623] |
| Alternative rejections | 2500 / 2500 |
| Empirical power for the declared ensemble | 1.0000 |
| Pointwise Wilson 95% interval | [0.99847, 1.00000] |
| Median null statistic | 482.814 |
| Median alternative statistic | 86539.754 |

The independent fitted comparison uses unrestricted `3 x 3` blocks inside the
same ranges. Its mean held-out difference `T_ind - T_common` is `+22.0031` under
the common truth and `-86730.1350` under the alternative. These predictive-score
comparisons are descriptive, without an additional calibrated evidence decision.

The size estimate is pointwise at the frozen truth. Power concerns the specified
separated alternative ensemble, and the intervals condition on the realized
Monte Carlo threshold. The local power curve above belongs to the partial
design; a local curve has not been measured for this four-channel design. Passing
its capacity/data ceilings and obtaining these residual results does not establish
every bridge-protocol condition or distinguish a physical bridge from a
calibrated standard-physics common response.

## Scalar QI and Cassini calculations

The scalar checks use the declared positive collinear reduction
`g = a * (1 - a_Q/(a+b))`, with `g = F/m`, `a_Q = 2*c^2/Theta`, and prescribed
residual `b`. The code verifies the exact root, the residual-dependent excess
`Delta = a-g`, the inverse residual relation, and the associated numerical
proxies. At fixed finite `b`, the high-acceleration excess approaches `a_Q` even
though the fractional correction tends to zero. For `b = a_Q`, the scalar map
has the simple-MOND algebraic form at the same input and acceleration scale;
that identity does not establish equivalence of complete theories.

The Cassini comparison rescales a specified persistent sunward perturbation in
the near-circular calculation of [Banik and Kroupa (2020)](https://arxiv.org/abs/2006.06000).
The approximately 2,130 km radial component follows from their Eq. (7),
`delta_r = x_0*(cos(phi)-1)`, at `phi = pi` with `x_0 = 1065 km`. It is distinct
from the approximately 7,000 km total in-plane displacement. The output contains
conditional sensitivity proxies, not a tracking-data analysis, a QI ephemeris
fit, or a universal observational exclusion. Source details and inputs are
recorded in [`results/qi_scalar_cassini_check.json`](results/qi_scalar_cassini_check.json).

## Reproducing the computations

The original simulation environment used CPython **3.12.14**, NumPy **2.3.5**, and Matplotlib
**3.10.8**. V13 was also checked on CPython 3.12.16. NumPy and Matplotlib are the only third-party dependencies; the
scalar/Cassini check uses the Python standard library. Install the repository's
[`requirements.txt`](requirements.txt) in a Python 3.12 environment.

First check the downloaded files with `sha256sum --check SHA256SUMS.txt`.
Use a working copy for reproduction because several programs regenerate files.
Run these V13 checks from the repository root with assertions enabled.

```bash
python3 scripts/qi_v9_checks.py
python3 scripts/qi_pair_checks.py
python3 scripts/qi_grouping_checks.py
python3 scripts/qi_orbit_mean.py
python3 code/bridge_field_checks.py
python3 code/bridge_portfolio_checks.py
python3 code/bridge_support_checks.py
python3 verification/replay_v4.py
python3 verification/verify_benchmarks.py
```

The posterior check downloads the pinned public archive. Run
`python3 verification/check_released_draws.py` or supply the path to a local
copy of `posterior_samples.npz` as its only argument to run offline.

To run the original simulation and plotting programs individually, use the
following commands from the same directory.

```bash
python3 scripts/qi_scalar_response.py
python3 scripts/qi_capacitor_scaling.py
python3 scripts/qi_scalar_cassini_check.py
python3 code/bridge_synthetic_demo.py
python3 code/bridge_partial_local_demo.py --design-only
python3 code/bridge_partial_local_demo.py
python3 code/bridge_four_channel_demo.py --design-only
python3 code/bridge_four_channel_demo.py
```

The supplied `figures/` directory must exist for the scalar-response script.
The bridge scripts also accept `--output-root PATH`; the Cassini script accepts
`--output PATH`. Normal runs overwrite their generated result and figure files.
Use a separate output directory or a separate working copy to retain the
distributed records unchanged.

For example, reproduce the four-channel experiment in a separate directory
using its original frozen arrays:

```bash
mkdir -p reproduction/results
cp results/bridge_four_channel_design.json reproduction/results/
python3 code/bridge_four_channel_demo.py --output-root reproduction --design-only
python3 code/bridge_four_channel_demo.py --output-root reproduction
```

The saved computational specifications precede Monte Carlo generation; they are
not claims of public preregistration. Seeds, draw order, estimators, quantile
rules, and software versions are recorded. Floating-point details may vary across
numerical libraries; the delivered four-channel loader verifies the configuration
and fixed arrays with declared tolerances and uses the saved arrays for the run.

## Numerical provenance

The original four-channel numerical record identifies the exact generating code
preserved as [`verification/bridge_four_channel_generating_v8.py`](verification/bridge_four_channel_generating_v8.py).
The active executable includes a loader correction for harmless numerical
roundoff. Its design and all reported numerical results are unchanged; a separate
complete rerun reproduced every recorded statistic and alternative block.
The [verification index](verification/README.md) explains the source hashes,
checks, and retained rerun evidence.

[`SHA256SUMS.txt`](SHA256SUMS.txt) records the checksums of the files supplied in
this computational release. From the repository root, verify them with
`sha256sum --check SHA256SUMS.txt`. The manifest excludes the unchanged historical
manuscript files and excludes itself.

## License

CC BY 4.0 — see [`LICENSE`](LICENSE). Externally cited works retain their own
licenses.
