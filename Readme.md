# Detectability Atlas

**Can your data even see the effect you are looking for?**

Before analyzing observational data for a small effect (e.g. 1/5000 on all-cause
mortality), three questions decide whether an answer is possible at all:

1. **Detection** - is the effect large enough to show up statistically?
2. **Structural possibility** - is the effect even compatible with the data?
3. **Masking** - could the healthy-vaccinee effect (HVE) hide a harmful effect?

This tool answers all three, **symmetrically in both directions** (harmful and
protective). It does **not** estimate causal effects and does **not** adjust for
confounding - it parameterizes confounding (`h`) and quantifies what
observational data could detect, and what is impossible regardless of sample size.

---

## TL;DR

For a 1/5000 effect on all-cause mortality (illustrative parameters below):

```
Harmful:     Not detectable. Masked by HVE for any h >= 0.037.
Protective:  Not detectable. Structurally impossible for p_C <= 7.4%.
```

**Two different reasons, same conclusion:** at this effect size, observational
data alone cannot resolve the question in either direction.

- Absence of a signal is **not** evidence of absence (harmful side).
- Presence of a signal is **not** evidence of cause (protective side).

---

## How to read this

### The 1/X convention

`1/X` means **one additional (harmful) or prevented (protective) event per X
doses**, counted over *all* doses and spread uniformly over the effect duration
`L`. Every bound below uses this same convention.

### The three bounds

| Bound | Direction | Question it answers | Formula |
|---|---|---|---|
| `X_min` | both | Can statistics see it at all? | `min(w,L) / [ L*w*mu*(1-h)*(z_a+z_b)*SE(w) ]` |
| `X_vis` | harmful | Does HVE mask it? | `1 / [ mu * h * L ]` |
| `X_max_tox` | harmful | Is it structurally impossible? | `1 / p_T` |
| `X_max_prot` | protective | Is it structurally impossible? | `1 / [ p_C * mu * (1-h) * L ]` |

with the standard error

```
SE(w) = sqrt( 1/(w*N_V*mu*(1-h)) + 1/(w*N_U*mu) )
```

**How to use them:**

- A harmful effect is **detectable** only if `X <= X_min`.
- A harmful effect is **masked by HVE** if `X >= X_vis`.
- A harmful effect is **impossible** if `X < X_max_tox`.
- A protective effect is **impossible** if `X < X_max_prot`.

### The parameters

| Symbol | Meaning | Typical value | Status |
|---|---|---|---|
| `h` | Healthy-vaccinee effect: relative mortality advantage of vaccinees | 0.5 (illustrative) | unknown, must be assumed |
| `L` | Effect duration in days | 180 (illustrative) | unknown |
| `w` | Observation window in days | = L (optimal) | study design |
| `mu` | Baseline (unvaccinated) daily mortality rate | 3e-5 (illustrative) | observable |
| `N_V` | Number of vaccinees | 6e6 (illustrative) | observable |
| `N_U` | Number of unvaccinated | 4e6 (illustrative) | observable |
| `p_C` | Disease-attributable fraction of all-cause mortality | 2-10% | **observable** |
| `p_T` | Maximum susceptible fraction of vaccinees for a toxic mechanism | 10-30% | **scenario assumption** |

Note: `p_C` is a cause-of-death share and can be measured. `p_T` is a
**population fraction** (how many vaccinees could ever be affected by the toxic
mechanism), not a cause-of-death share - you must assume it as a scenario.

---

## The visible range

With the illustrative parameters (`h = 0.5`, `L = 180`, `p_C = 0.05`,
`p_T = 0.20`):

```
Protective:    7,407 <= X <= 9,866     (a 33% window in X)
Harmful:           5 <= X <   370      (a factor of 74 in X)
```

These ranges are **disjoint**. Everything in the gap between them cannot be
reached in either direction - the data is blind to it.

The structural bounds (`p_C`, `p_T`) are more trustworthy than the detection
threshold `X_min`, because `X_min` depends on the unknown `h`.

---

## The figure

![Atlas](output/detectability-atlas/atlas_w_eq_L.png)

- **Left (harmful):** `X_min` (detection), `X_vis` (masking), `X_max_tox` (structural).
- **Right (protective):** `X_min` (detection), `X_max_prot` (structural).
- **Red dashed line:** the 1/5000 benchmark.

The figure assumes the optimal window `w = L`. All parameters shown are
illustrative - calibrate them to your data.

### Why w = L matters

`X_min` is maximized when the observation window `w` matches the effect duration
`L`. Since `L` is unknown in practice, real-world detectability lies **below**
the `w = L` curve. The hero figure is a best case.

```
w < L : X_min rises with w   (more of the effect becomes visible)
w = L : MAXIMUM (optimum)
w > L : X_min falls with w   (only background noise is added)
```

---

## Worked example: Czech FOI dataset

Could the Czech FOI data (~11M individuals, 2021-2022) distinguish a causal
vaccine effect from HVE on all-cause mortality?

```
Harmful:     1/5000 masked by any h >= 0.037.
             Absence of signal is not evidence of absence.

Protective:  1/5000 structurally impossible for p_C <= 7.4%.
             Presence of signal is not evidence of cause.
```

Symmetric conclusion: for 1/5000 on all-cause mortality, observational data
alone cannot resolve the question in either direction. The protective range is
blocked by `p_C`, the harmful range by `X_vis`.

---

## What this tool does NOT do

- Does **not** estimate causal effects (in either direction).
- Does **not** adjust for confounding - it parameterizes it (`h`).
- Does **not** replace target-trial emulation, negative controls,
  instrumental variables, or randomization.
- Is **not** a novel statistical method: textbook power analysis for Poisson
  rates, with an HVE-adjusted baseline, a visibility bound, and two structural
  bounds.

## Limitations

- **`X_min` assumes known `h`** (best case). Real detectability with unknown
  `h` is lower.
- **Uniform effect over `L`.** Conservative for waning effects,
  anti-conservative for delayed onset.
- **Normal approximation.** Accurate for expected counts >= 10; for very small
  windows (`E_V ~ 1000`) empirical power deviates ~5% (Poisson skewness). The
  script prints `CHECK` then - expected, not a bug.
- **`h` is unknown.** The tool shows how detectability depends on `h`; it
  cannot tell you which `h` is correct.
- **`p_C`, `p_T` must be specified.** `p_C` is observable; `p_T` is a
  susceptible-fraction scenario assumption. The choice matters.
- **`X_max_tox = 1/p_T` is a scenario bound**, nearly constant in `h` by design.
- **`X_vis` uses the per-all-doses convention** (`1/(mu*h*L)`). If you instead
  define `1/X` per *susceptible* dose, `X_vis`, `X_max_tox` and `X_min` must all
  be rescaled consistently.
- **Parameters are illustrative** (`N_V=6e6`, `N_U=4e6`, `mu=3e-5`, `p_C=0.05`,
  `p_T=0.20`). Calibrate before drawing conclusions.

---

## Run

```bash
pip install numpy matplotlib
python Detectability-atlas.py
```

The script writes five PNGs to `output/detectability-atlas/` and prints four
verification blocks:

1. Consistency check
2. Monotonicity check
3. Monte-Carlo power in both directions
4. Structural bounds + the 1/5000 verdict

## Who should use it

- Planning observational analyses with rare events, aggregated endpoints
  (all-cause mortality), and likely unmeasured confounding (vaccine safety,
  drug safety, policy).
- Checking whether a claimed "no harmful effect" or "protective effect" is
  real, or a power / confounding / structural artefact.
- Explaining that "no significant effect" does not mean "no effect" - and that
  "not enough power", "structurally impossible", and "masked by confounding"
  are **three different reasons**.

## Status

Methodological note, not a framework. The mathematics is correct and
Monte-Carlo-verified in **both** directions. Cite as a planning tool, not as a
solution to confounding.

## License

GPL-3.0
