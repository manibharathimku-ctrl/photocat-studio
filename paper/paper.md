---
title: 'PhotoCat Studio: A browser-based workbench for nonlinear photocatalytic kinetics, methodological diagnostics, and energy figures-of-merit'
tags:
  - photocatalysis
  - UV-Vis spectroscopy
  - nonlinear regression
  - chemical kinetics
  - electrical energy per order
  - JavaScript
authors:
  - name: M. Ramesh Babu
    orcid: 0000-0000-0000-0000 # Replace with your ORCID iD before submission
    affiliation: 1
affiliations:
  - name: Independent Researcher, Salem, Tamil Nadu, India # Update if submitting with an institutional affiliation
    index: 1
date: 3 December 2026
bibliography: paper.bib
---

# Summary

**PhotoCat Studio** is an open-source, zero-installation browser application for analyzing ultraviolet–visible (UV–Vis) spectroscopic datasets from heterogeneous photocatalytic pollutant degradation experiments. Designed to operate entirely client-side without external backend dependencies, the software parses raw multi-file batch scans and multi-column spectral matrices exported by commercial spectrophotometers, applies configurable baseline drift correction, separates dark adsorption–desorption equilibration from illuminated degradation, and fits four competing kinetic models on a common normalized concentration scale ($C_t/C_0$). Beyond curve fitting, PhotoCat Studio integrates automated methodological guardrails—detecting Beer–Lambert absorbance saturation, low-absorbance linearization noise, visible-light dye self-sensitization risks, spectral peak shifts, and negative scavenger inhibition artifacts—while computing catalyst mass-normalized ($k/m$), BET surface-area-normalized ($k_{\text{BET}}$), and IUPAC electrical energy per order ($E_{\text{EO}}$) metrics alongside synchronized vector publication figures and multi-sheet Excel workbooks.

# Statement of need

Heterogeneous photocatalysis is widely investigated for removing organic dyes, pharmaceuticals, and recalcitrant micropollutants from water. Despite thousands of experimental studies published annually, routine data analysis is still performed manually in general-purpose spreadsheets or proprietary plotting packages. This ad hoc workflow frequently introduces documented methodological errors that undermine reproducibility and cross-laboratory benchmarking [@Ohtani2010; @Ohtani2016]:

1. **Log-linearization bias:** Fitting pseudo-first-order (PFO) kinetics exclusively via linear regression of $\ln(C_0/C_t) = k_1 t$ distorts error variance and amplifies instrument noise at low late-stage absorbance ($A_t < 0.03\text{ AU}$), introducing systematic bias in apparent rate constants relative to nonlinear regression on untransformed $C_t/C_0$ observations.
2. **Inconsistent model comparison:** Comparing pseudo-first-order, pseudo-zero-order (PZO), and pseudo-second-order (PSO) models using $R^2$ computed in different transformed coordinate spaces favors whichever transform compresses variance rather than the model that best predicts observed concentrations.
3. **Conflation of adsorption, photolysis, and decolorization:** Failing to separate dark adsorption uptake ($\theta_{\text{ads}}$) and catalyst-free photolysis from photocatalytic decay—or reporting UV–Vis chromophore attenuation at $\lambda_{\max}$ as complete mineralization without Total Organic Carbon (TOC) or Chemical Oxygen Demand (COD) measurements—inflates apparent catalyst activity.
4. **Unflagged experimental artifacts:** Visible-light irradiation of colored dyes over wide-bandgap semiconductors ($E_g > 3.0\text{ eV}$) can induce dye self-sensitized electron injection rather than true semiconductor photocatalysis [@Yan2006], while chemical radical quenchers such as *p*-benzoquinone (*p*-BQ) or EDTA can react directly with substrates or paradoxically accelerate decay [@Nosaka2017].
5. **Misapplied energy figures-of-merit:** The IUPAC electrical energy per order ($E_{\text{EO}}$) metric is formally defined only for first-order kinetic regimes [@Bolton2001], yet it is routinely reported for zero-order antibiotic degradation without specifying whether lamp-only or wall-plug electrical power was used.

PhotoCat Studio addresses these gaps by consolidating automated spectroscopic ingestion, direct nonlinear parameter estimation, residual inspection, and explicit peer-review guardrails into an accessible, reproducible workflow for catalysis researchers and graduate students.

# Software design and mathematical methods

PhotoCat Studio (v3.3.1) is implemented in modular client-side JavaScript paired with pure Scalable Vector Graphics (SVG) rendering and SheetJS for Excel/CSV interoperability. All calculations execute locally in the user's browser, preserving unpublished laboratory data privacy and eliminating server maintenance costs.

## Kinetic modeling and residual diagnostics

After automated header stripping and baseline subtraction, illuminated observations ($t \ge t_{\text{start}}$, with relative illumination time $\tau = t - t_{\text{start}}$ and normalized concentration $y_i = A(\tau_i)/A(t_{\text{start}}) = C_t/C_0$) are fitted across four single-parameter models that strictly honor the physical boundary condition $y(0) = 1$:

- **Nonlinear PFO (PFO-NL):** $y(\tau) = \exp(-k_{1,\text{NL}}\tau)$, solved directly in untransformed $C_t/C_0$ space via Gauss–Newton nonlinear least squares using the analytical Jacobian $J_i = -\tau_i \exp(-k\tau_i)$. Parameter uncertainty is reported as an approximate two-tailed 95% confidence interval, $\pm t_{0.975,\nu}\sqrt{s^2 (J^\top J)^{-1}}$ with $\nu = n - 1$ degrees of freedom (using tabulated quantiles for $\nu \le 30$ and a three-term Cornish–Fisher expansion for $\nu > 30$). Nonlinear $R^2 = 1 - \text{SSE}/\text{SST}$ is reported uncapped so poor constrained fits transparently return negative values.
- **Linearized PFO (PFO-Lin):** Origin-constrained regression of $\ln(1/y_i) = k_{1,\text{lin}}\tau_i$, with an optional Beer–Lambert guard excluding noisy late-stage points ($A_t < 0.03\text{ AU}$) and explicit reporting of linearization bias, $(k_{1,\text{lin}} - k_{1,\text{NL}})/k_{1,\text{NL}}$.
- **Pseudo-Zero-Order (PZO):** Origin-constrained fit of $y_i - 1 = -k_{0,\text{norm}}\tau_i$, converted to concentration units $k_0 = C_0 k_{0,\text{norm}}$ ($\text{mg L}^{-1}\text{ min}^{-1}$).
- **Pseudo-Second-Order (PSO):** Origin-constrained fit of $(1/y_i - 1) = k_{2,\text{norm}}\tau_i$.

All four models are back-transformed to $C_t/C_0$ space and ranked strictly by root-mean-square error (RMSE) over identical light-phase observations. A dedicated residual diagnostics panel displays observed minus predicted $C_t/C_0$ residuals, mean residual, residual RMS, and sign-change counts to expose systematic curvature.

## Normalization, energy metrics, and methodological guardrails

When optional reactor and characterization parameters are supplied, PhotoCat Studio computes catalyst mass-normalized activity ($k/m$), surface-area-normalized activity ($k_{\text{BET}} = k_{1,\text{NL}}/(m_{\text{cat}} S_{\text{BET}})$), and IUPAC electrical energy per order [@Bolton2001]:

$$E_{\text{EO}} = \frac{1000 \ln(10) \, P}{60 \, V \, k_{1,\text{NL}}} \approx \frac{38.3764 \, P}{V \, k_{1,\text{NL}}} \quad (\text{kWh m}^{-3}\text{ order}^{-1})$$

where $P$ is electrical power ($\text{W}$, explicitly labeled as lamp-only or wall-plug) and $V$ is treated solution volume ($\text{mL}$). If PFO-NL is outperformed by PZO/PSO or exhibits $R^2 < 0.90$, $E_{\text{EO}}$ is flagged with a caution badge advising electrical energy per mass ($E_{\text{EM}}$). Automated warning banners additionally alert users to Beer–Lambert saturation ($A_0 > 1.8\text{ AU}$), spectral peak shifts ($\Delta\lambda_{\max} \ge 3\text{ nm}$), visible-light dye self-sensitization ($E_g > 3.0\text{ eV}$), and negative scavenger inhibition (rate enhancement artifacts).

# Numerical validation

To verify numerical accuracy prior to publication, PhotoCat Studio's Gauss–Newton PFO-NL solver, Jacobian standard errors, 95% confidence intervals, RMSE evaluator, and $E_{\text{EO}}$ routine were independently benchmarked against `scipy.optimize.curve_fit` (trust-region reflective solver with analytical Jacobian and residual-scaled covariance, `absolute_sigma=False`) and `scipy.stats.t.ppf` in SciPy [@Virtanen2020] using the companion script `validate_photocat_v3_3_1.py`.

| Validation Dataset | $n$ | $k_{1,\text{NL}}$ PhotoCat ($\text{min}^{-1}$) | $k_{1,\text{NL}}$ SciPy ($\text{min}^{-1}$) | Rel. Diff ($k_1$) | $\pm 95\%$ CI PhotoCat | $\pm 95\%$ CI SciPy | RMSE ($C_t/C_0$) | Best Model |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `sample_MB_UVVis_matrix.csv` (full) | 7 | 0.024425 | 0.024425 | $0.00 \times 10^{0}$ | 0.000133 | 0.000133 | 0.001488 | PFO-NL |
| `sample_MB_UVVis_matrix.csv` ($t_{\text{start}}=15\text{ m}$) | 6 | 0.024446 | 0.024446 | $3.21 \times 10^{-11}$ | 0.000252 | 0.000252 | 0.002447 | PFO-NL |
| Demo 1: Bare ZnO (MB) | 9 | 0.007426 | 0.007426 | $2.44 \times 10^{-10}$ | 0.000082 | 0.000082 | 0.003684 | PFO-NL |
| Demo 1: 5% CuO/ZnO (MB) | 9 | 0.026969 | 0.026969 | $3.68 \times 10^{-13}$ | 0.000194 | 0.000194 | 0.002272 | PFO-NL |
| Demo 2: $\text{BiVO}_4$/$\text{g-C}_3\text{N}_4$ (TC, PZO) | 7 | 0.012337 | 0.012337 | $1.15 \times 10^{-10}$ | 0.002064 | 0.002064 | 0.048352 | PZO |
| Edge Case: Fast Decay ($A_t < 0.03\text{ AU}$ tail) | 8 | 0.085341 | 0.085341 | $7.17 \times 10^{-14}$ | 0.000600 | 0.000600 | 0.001925 | PFO-NL |
| High-Freq Sampling ($n = 36$, $\nu = 35$) | 36 | 0.022043 | 0.022043 | $6.64 \times 10^{-14}$ | 0.000077 | 0.000077 | 0.003050 | PFO-NL |

Across all seven benchmark cases, $k_{1,\text{NL}}$ and its standard error agreed with SciPy to within $2.44 \times 10^{-10}$ relative difference, while RMSE matched to machine precision ($\le 1.82 \times 10^{-17}$). Relative differences in 95% confidence intervals ($\le 1.63 \times 10^{-4}$) and $E_{\text{EO}}$ ($4.75 \times 10^{-7}$) reflect only PhotoCat Studio's three-decimal Student-$t$ lookup table (for $\nu \le 30$; Cornish–Fisher error is $5.29 \times 10^{-7}$ at $\nu = 35$) and four-decimal Bolton prefactor. Notably, in the tetracycline zero-order test case (Demo 2), the RMSE selector correctly identified PZO over PFO while flagging a $+9.88\%$ log-linearization bias. *(Note to author: before journal submission, add 3–5 real experimental UV–Vis datasets from your laboratory or open-access supplementary files to this table.)*

# Acknowledgements

The author acknowledges the open-source maintainers of SheetJS and SciPy, whose tools enabled spreadsheet interoperability and independent numerical verification. *[Add any funding, institutional, or AI-assistance disclosure statement required by your target journal here.]*

# References
