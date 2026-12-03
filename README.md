# PhotoCat Studio (v3.3.2)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24796247.svg)](https://doi.org/10.5281/zenodo.24796247)

A zero-installation, client-side browser workbench for **UV–Vis photocatalytic spectral analysis**, **four-model nonlinear kinetic modelling**, **residual & methodological diagnostics**, **catalyst mass and BET surface-area normalization ($k/m$, $k_{\text{BET}}$)**, and **IUPAC electrical energy per order ($E_{\text{EO}}$)** analysis.

> **Live Web App:** https://photocatstudio.netlify.app/

## Repository Structure

```text
photocat-studio/
├── index.html                                           # Core 5-tab journal-release web interface (loads ./src/kinetics.js)
├── src/
│   └── kinetics.js                                      # Pure DOM-free UMD parser, kinetic solver & energy module
├── standalone/
│   └── PhotoCat_Studio_v3_3_1_standalone.html           # Self-contained single-file bundle (includes exploratory Select tab)
├── tests/
│   └── kinetics.test.js                                 # 11 automated Node.js unit tests (zero npm dependencies)
├── validation/
│   ├── validate_photocat_v3_3_1.py                      # Independent SciPy curve_fit numerical benchmark (7 cases)
│   └── photocat_v3_3_1_validation_results.csv           # Verified SciPy benchmark output table
├── data/
│   └── sample_MB_UVVis_matrix.csv                       # Synthetic multi-column Methylene Blue UV–Vis matrix
├── paper/
│   ├── paper.md                                         # JOSS software manuscript
│   └── paper.bib                                        # Verified BibTeX references
├── manuscript/
│   ├── PhotoCat_Studio_Software_Manuscript_v3_3_1.docx  # Revised software article manuscript (Word)
│   └── PhotoCat_Studio_JCE_Manuscript_v3_3_1.docx       # J. Chem. Educ. Technology Report + Student Handout (Word)
├── .github/workflows/ci.yml                             # GitHub Actions CI (Node.js unit tests + SciPy benchmark)
├── netlify.toml                                         # Zero-config Netlify static deployment settings
├── .gitignore
├── package.json
├── CITATION.cff
├── LICENSE                                              # MIT License
└── README.md
```

## Quick Start (Browser)

1. **Modular Journal Release (Recommended for GitHub Pages / Netlify):** Open `index.html` alongside `src/kinetics.js`, or deploy the repository root directly to Netlify or GitHub Pages.
2. **Single-File Standalone Bundle:** Open `standalone/PhotoCat_Studio_v3_3_1_standalone.html` directly in Chrome, Edge, Firefox, or Safari. *(Note: the exploratory material-screening `Select` tab in the standalone bundle is a rule-based planning aid outside the validated kinetic core.)*
3. Click **Demo 1: MB + CuO/ZnO** or **Demo 2: Tetracycline (PZO)** to inspect synthetic demonstration workflows, or upload `data/sample_MB_UVVis_matrix.csv` via **Upload → Mode B: Single Matrix**.

## Running Automated Tests & SciPy Validation

### 1. JavaScript Unit Tests (Node.js >= 18, zero npm installs required)
```bash
npm test
```

### 2. Independent SciPy Numerical Validation
```bash
pip install numpy pandas scipy
python validation/validate_photocat_v3_3_1.py --csv data/sample_MB_UVVis_matrix.csv --out validation/photocat_v3_3_1_validation_results.csv
```

Across all 7 built-in and CSV validation cases (including high-frequency sampling at $\nu = 35$ using the Cornish–Fisher Student-$t$ expansion), $k_{1,\text{NL}}$ and its standard error agree with `scipy.optimize.curve_fit` to within $2.44 \times 10^{-10}$ relative difference, and RMSE in $C_t/C_0$ space matches to floating-point machine precision ($\le 1.82 \times 10^{-17}$).

## Scope & Reproducibility

Built-in demonstration datasets are synthetic and serve solely to illustrate software operation. When reporting results processed with PhotoCat Studio, archive your original spectrophotometer export files, the exported 5-sheet Excel workbook (recording baseline mode, power basis, irradiance, catalyst loading, BET area, and model selection), and the software version (`v3.3.1`).

## License

Released under the **MIT License**. See [LICENSE](LICENSE).
## Citation

If you use **PhotoCat Studio** in your research, please cite it as:

> Subramaniam, M. B. (2026). *PhotoCat Studio* (v3.3.2). Zenodo. https://doi.org/10.5281/zenodo.24796247

```bibtex
@software{subramaniam_2026_photocat_studio,
  author       = {Subramaniam, Mani Bharathi},
  title        = {PhotoCat Studio},
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v3.3.2},
  doi          = {10.5281/zenodo.24796247},
  url          = {https://doi.org/10.5281/zenodo.24796247}
}
```
