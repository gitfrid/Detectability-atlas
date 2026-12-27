# Detectability Atlas

Before you analyze observational data for a small effect, ask three questions:
**Could you even see it? Is it structurally possible? And if it is harmful,
would the healthy-vaccinee effect (HVE) mask it?**

This tool answers all three, symmetrically, in two directions. It does **not**
estimate causal effects and does **not** adjust for confounding — it
parameterizes confounding (`h`) and quantifies what observational data could
detect, and what is impossible regardless of sample size.

## 1/5000 on all-cause mortality: can the data show it?

```
Harmful:     No.  Masked by HVE for any h >= 0.037.
Protective:  No.  Structurally impossible for p_C <= 7.4%.

Two different reasons. Both say: the data cannot resolve at this size.
```

(illustrative: `h = 0.5`, `L = 180`, `p_C = 0.05`, `p_T = 0.20`)

## The figure

![Atlas](output/detectability-atlas/atlas_w_eq_L.png)

Left (harmful): `X_min` (detection), `X_vis` (masking), `X_max_tox` (structural).
Right (protective): `X_min` (detection), `X_max_prot` (structural).
Red dashed line: the 1/5000 benchmark. Assumes the optimal window `w = L`.
`N_V`, `N_U`, `mu`, `p_C`, `p_T` are illustrative — calibrate to your data.

## Convention

`1/X` = one additional (harmful) or prevented (protective) event **per X doses**
(per *all* doses), spread uniformly over the effect duration `L`. Every bound
below uses this same convention.

## Three bounds, two directions

```
Detection (both directions, h known / adjusted):
    X_min(h, w, L) = min(w,L) / [ L*w*mu*(1-h)*(z_a+z_b)*SE(w) ]
    SE(w)          = sqrt( 1/(w*N_V*mu*(1-h)) + 1/(w*N_U*mu) )
    Detectable iff X <= X_min.

Protective structural bound:
    X_max_prot(h, L; p_C) = 1 / [ p_C * mu * (1-h) * L ]
    Protective effects with X < X_max_prot are impossible.

Harmful structural ceiling:
    X_max_tox(p_T) = 1 / p_T
    Harmful effects with X < X_max_tox are impossible.

Harmful visibility (masking, unadjusted, w = L):
    X_vis(h, L) = 1 / [ mu * h * L ]
    Harm masked by HVE iff X >= X_vis.
    Cause-specific variant: X_vis_cause = 1/(mu*h*p_T*L).
```

where

- `p_C` = disease-attributable fraction of ACM (~2–10%, observable).
- `p_T` = maximum **susceptible fraction** of vaccinees for a toxic mechanism
  (~10–30%, a scenario assumption — a population fraction, not a cause-of-death
  share).

`X_min` is a **best case**: it assumes `h` is known and perfectly adjusted for.
With unknown `h`, real detectability is lower.

## The visible range (illustrative: h=0.5, L=180, p_C=0.05, p_T=0.20)

```
Protective:    7,407 <= X <= 9,866     (a 33% window in X)
Harmful:           5 <= X <   370     (a factor of 74 in X)
```

These ranges are **disjoint**. Everything in the gap cannot be reached in either
direction — the data is blind to it. The structural bounds (`p_C`, `p_T`) are
more trustworthy than the detection threshold, which depends on the unknown `h`.

## Why w = L matters

`X_min` is maximized when the observation window `w` matches the effect duration
`L`. In practice `L` is unknown, so real-world detectability lies **below** the
`w = L` curve. The hero figure is a best case.

```
w < L : X_min rises with w   (more of the effect visible)
w = L : MAXIMUM (optimum)
w > L : X_min falls with w   (only background noise added)
```

## Worked example: Czech FOI dataset

Could the Czech FOI data (~11M individuals, 2021–2022) distinguish a causal
vaccine effect from HVE on ACM?

```
Harmful:     1/5000 masked by any h >= 0.037.
             Absence of signal is not evidence of absence.

Protective:  1/5000 structurally impossible for p_C <= 7.4%.
             Presence of signal is not evidence of cause.
```

Symmetric conclusion: for 1/5000 on ACM, observational data alone cannot resolve
the question in either direction. The protective range is blocked by `p_C`, the
harmful range by `X_vis`.

## What this tool does NOT do

- Does not estimate causal effects (neither direction).
- Does not adjust for confounding — it parameterizes it (`h`).
- Does not replace target-trial emulation, negative controls, IVs, or randomization.
- Is not a novel statistical method: textbook power analysis for Poisson rates,
  with an HVE-adjusted baseline, a visibility bound, and two structural bounds.

## Limitations

- **`X_min` assumes known `h`** (best case). Real detectability with unknown `h`
  is lower.
- **Uniform effect over `L`.** Conservative for waning effects, anti-conservative
  for delayed onset.
- **Normal approximation.** Accurate for expected counts >= 10; for very small
  windows (`E_V ~ 1000`) empirical power deviates ~5% (Poisson skewness). The
  script prints `CHECK` then — expected, not a bug.
- **`h` is unknown.** The tool shows how detectability depends on `h`; it cannot
  tell you which `h` is correct.
- **`p_C`, `p_T` must be specified.** `p_C` is observable; `p_T` is a susceptible-
  fraction scenario assumption. The choice matters.
- **`X_max_tox = 1/p_T` is a scenario bound**, nearly constant in `h` by design.
- **`X_vis` uses the per-all-doses convention** (`1/(mu*h*L)`). If you instead
  define `1/X` per *susceptible* dose, `X_vis`, `X_max_tox` and `X_min` must all
  be rescaled consistently.
- **Parameters are illustrative** (`N_V=6e6`, `N_U=4e6`, `mu=3e-5`, `p_C=0.05`,
  `p_T=0.20`). Calibrate before drawing conclusions.

## Run

```bash
pip install numpy matplotlib
python Detectability-atlas.py
```

Writes five PNGs to `output/detectability-atlas/` and prints four verification
blocks (consistency, monotonicity, Monte-Carlo power in both directions, and the
structural bounds + 1/5000 verdict).

## Who should use it

- Planning observational analyses with rare events, aggregated endpoints (ACM),
  and likely unmeasured confounding (vaccine safety, drug safety, policy).
- Checking whether a claimed "no harmful effect" or "protective effect" is real
  or a power / confounding / structural artefact.
- Explaining that "no significant effect" ≠ "no effect", and that "not enough
  power", "structurally impossible", and "masked by confounding" are three
  different reasons.

## Status

Methodological note, not a framework. The mathematics is correct and
Monte-Carlo-verified in **both** directions. Cite as a planning tool, not as a
solution to confounding.

License: GPL-3.0.
