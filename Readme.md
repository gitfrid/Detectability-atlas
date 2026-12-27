\# Detectability Atlas



Before you analyze observational data for a small effect, ask three questions:

\*\*Could you even see it? Is it structurally possible? And if it is harmful,

would the healthy-vaccinee effect (HVE) mask it?\*\*



This tool answers all three, symmetrically, in two directions. It does \*\*not\*\*

estimate causal effects and does \*\*not\*\* adjust for confounding — it

parameterizes confounding (`h`) and quantifies what observational data could

detect, and what is impossible regardless of sample size.



\## 1/5000 on all-cause mortality: can the data show it?



```

Harmful:     No.  Masked by HVE for any h >= 0.037.

Protective:  No.  Structurally impossible for p\_C <= 7.4%.



Two different reasons. Both say: the data cannot resolve at this size.

```



(illustrative: `h = 0.5`, `L = 180`, `p\_C = 0.05`, `p\_T = 0.20`)



\## The figure



!\[Atlas](output/detectability-atlas/atlas\_w\_eq\_L.png)



Left (harmful): `X\_min` (detection), `X\_vis` (masking), `X\_max\_tox` (structural).

Right (protective): `X\_min` (detection), `X\_max\_prot` (structural).

Red dashed line: the 1/5000 benchmark. Assumes the optimal window `w = L`.

`N\_V`, `N\_U`, `mu`, `p\_C`, `p\_T` are illustrative — calibrate to your data.



\## Convention



`1/X` = one additional (harmful) or prevented (protective) event \*\*per X doses\*\*

(per \*all\* doses), spread uniformly over the effect duration `L`. Every bound

below uses this same convention.



\## Three bounds, two directions



```

Detection (both directions, h known / adjusted):

&#x20;   X\_min(h, w, L) = min(w,L) / \[ L\*w\*mu\*(1-h)\*(z\_a+z\_b)\*SE(w) ]

&#x20;   SE(w)          = sqrt( 1/(w\*N\_V\*mu\*(1-h)) + 1/(w\*N\_U\*mu) )

&#x20;   Detectable iff X <= X\_min.



Protective structural bound:

&#x20;   X\_max\_prot(h, L; p\_C) = 1 / \[ p\_C \* mu \* (1-h) \* L ]

&#x20;   Protective effects with X < X\_max\_prot are impossible.



Harmful structural ceiling:

&#x20;   X\_max\_tox(p\_T) = 1 / p\_T

&#x20;   Harmful effects with X < X\_max\_tox are impossible.



Harmful visibility (masking, unadjusted, w = L):

&#x20;   X\_vis(h, L) = 1 / \[ mu \* h \* L ]

&#x20;   Harm masked by HVE iff X >= X\_vis.

&#x20;   Cause-specific variant: X\_vis\_cause = 1/(mu\*h\*p\_T\*L).

```



where



\- `p\_C` = disease-attributable fraction of ACM (\~2–10%, observable).

\- `p\_T` = maximum \*\*susceptible fraction\*\* of vaccinees for a toxic mechanism

&#x20; (\~10–30%, a scenario assumption — a population fraction, not a cause-of-death

&#x20; share).



`X\_min` is a \*\*best case\*\*: it assumes `h` is known and perfectly adjusted for.

With unknown `h`, real detectability is lower.



\## The visible range (illustrative: h=0.5, L=180, p\_C=0.05, p\_T=0.20)



```

Protective:    7,407 <= X <= 9,866     (a 33% window in X)

Harmful:           5 <= X <   370     (a factor of 74 in X)

```



These ranges are \*\*disjoint\*\*. Everything in the gap cannot be reached in either

direction — the data is blind to it. The structural bounds (`p\_C`, `p\_T`) are

more trustworthy than the detection threshold, which depends on the unknown `h`.



\## Why w = L matters



`X\_min` is maximized when the observation window `w` matches the effect duration

`L`. In practice `L` is unknown, so real-world detectability lies \*\*below\*\* the

`w = L` curve. The hero figure is a best case.



```

w < L : X\_min rises with w   (more of the effect visible)

w = L : MAXIMUM (optimum)

w > L : X\_min falls with w   (only background noise added)

```



\## Worked example: Czech FOI dataset



Could the Czech FOI data (\~11M individuals, 2021–2022) distinguish a causal

vaccine effect from HVE on ACM?



```

Harmful:     1/5000 masked by any h >= 0.037.

&#x20;            Absence of signal is not evidence of absence.



Protective:  1/5000 structurally impossible for p\_C <= 7.4%.

&#x20;            Presence of signal is not evidence of cause.

```



Symmetric conclusion: for 1/5000 on ACM, observational data alone cannot resolve

the question in either direction. The protective range is blocked by `p\_C`, the

harmful range by `X\_vis`.



\## What this tool does NOT do



\- Does not estimate causal effects (neither direction).

\- Does not adjust for confounding — it parameterizes it (`h`).

\- Does not replace target-trial emulation, negative controls, IVs, or randomization.

\- Is not a novel statistical method: textbook power analysis for Poisson rates,

&#x20; with an HVE-adjusted baseline, a visibility bound, and two structural bounds.



\## Limitations



\- \*\*`X\_min` assumes known `h`\*\* (best case). Real detectability with unknown `h`

&#x20; is lower.

\- \*\*Uniform effect over `L`.\*\* Conservative for waning effects, anti-conservative

&#x20; for delayed onset.

\- \*\*Normal approximation.\*\* Accurate for expected counts >= 10; for very small

&#x20; windows (`E\_V \~ 1000`) empirical power deviates \~5% (Poisson skewness). The

&#x20; script prints `CHECK` then — expected, not a bug.

\- \*\*`h` is unknown.\*\* The tool shows how detectability depends on `h`; it cannot

&#x20; tell you which `h` is correct.

\- \*\*`p\_C`, `p\_T` must be specified.\*\* `p\_C` is observable; `p\_T` is a susceptible-

&#x20; fraction scenario assumption. The choice matters.

\- \*\*`X\_max\_tox = 1/p\_T` is a scenario bound\*\*, nearly constant in `h` by design.

\- \*\*`X\_vis` uses the per-all-doses convention\*\* (`1/(mu\*h\*L)`). If you instead

&#x20; define `1/X` per \*susceptible\* dose, `X\_vis`, `X\_max\_tox` and `X\_min` must all

&#x20; be rescaled consistently.

\- \*\*Parameters are illustrative\*\* (`N\_V=6e6`, `N\_U=4e6`, `mu=3e-5`, `p\_C=0.05`,

&#x20; `p\_T=0.20`). Calibrate before drawing conclusions.



\## Run



```bash

pip install numpy matplotlib

python Detectability-atlas.py

```



Writes five PNGs to `output/detectability-atlas/` and prints four verification

blocks (consistency, monotonicity, Monte-Carlo power in both directions, and the

structural bounds + 1/5000 verdict).



\## Who should use it



\- Planning observational analyses with rare events, aggregated endpoints (ACM),

&#x20; and likely unmeasured confounding (vaccine safety, drug safety, policy).

\- Checking whether a claimed "no harmful effect" or "protective effect" is real

&#x20; or a power / confounding / structural artefact.

\- Explaining that "no significant effect" ≠ "no effect", and that "not enough

&#x20; power", "structurally impossible", and "masked by confounding" are three

&#x20; different reasons.



\## Status



Methodological note, not a framework. The mathematics is correct and

Monte-Carlo-verified in \*\*both\*\* directions. Cite as a planning tool, not as a

solution to confounding.



License: GPL-3.0.

