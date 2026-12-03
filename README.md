# tidyMacro 

![License](https://img.shields.io/badge/license-MIT-orange)&nbsp;
[![CRAN](https://www.r-pkg.org/badges/version/tidyMacro)](https://cran.r-project.org/package=tidyMacro)&nbsp;
[![PyPI](https://img.shields.io/pypi/v/tidyMacro)](https://pypi.org/project/tidyMacro/)&nbsp;
[![Documentation](https://img.shields.io/badge/docs-website-blue)](https://tidymacro.netlify.app/)

tidyMacro is an R and Python package for fast estimation and identification of Structural Vector Autoregressions (SVARs) and Local Projections (LPs). Full documentation and a replication gallery of published studies are available at [https://tidymacro.netlify.app](https://tidymacro.netlify.app).

## One C++ core, two languages

The estimators are written once, in C++ with the [Armadillo](https://arma.sourceforge.net/) linear algebra library. The R and Python packages are thin interfaces to this one core:

- **R:** bound with [Rcpp](https://www.rcpp.org/) and [RcppArmadillo](https://github.com/RcppCore/RcppArmadillo).
- **Python:** the same C++ files are compiled with [nanobind](https://github.com/wjakob/nanobind).

Every function has the same name and arguments in both languages, and a model gives the same numbers in R and Python. The Python package is tested against reference outputs of the R package.

## Installation

### R

```r
# Stable release from CRAN
install.packages("tidyMacro")

# Most recent development version from GitHub
# install.packages("remotes")
remotes::install_github("muhsinciftci/tidyMacro")
```

The GitHub version compiles C++ code: on Windows it needs [Rtools](https://cran.r-project.org/bin/windows/Rtools/), on macOS the Xcode command line tools (`xcode-select --install`).

### Python

```bash
# Stable release from PyPI (prebuilt wheels: Linux and macOS 11+, Python >= 3.10)
pip install tidyMacro
pip install "tidyMacro[plot]"     # with plotnine for the plots

# Most recent development version from GitHub
pip install "git+https://github.com/muhsinciftci/tidyMacro.git#subdirectory=python"
```

The GitHub version compiles the C++ core. It needs a C++17 compiler, CMake (3.18 or later), the Armadillo headers and BLAS/LAPACK, for example `brew install armadillo libomp` (macOS) or `apt install libarmadillo-dev liblapack-dev` (Debian/Ubuntu). OpenMP is optional; without it the code runs on one thread. There are no Windows wheels yet.

```python
import tidyMacro as tm
```

## How tidyMacro is built and checked

tidyMacro is developed with AI coding agents, under significant human review, and every method is checked against the original studies.

### Multi-agent development

The code is written mainly with Claude (Claude Code). Codex independently cross-checks the work. Each agent has a narrow role:

| Agent                      | Role                                                                                                         |
| -------------------------- | ------------------------------------------------------------------------------------------------------------ |
| C++ engineer               | Implements and refactors the RcppArmadillo routines                                                          |
| Numerical-methods reviewer | Checks the econometrics and numerics of VAR, SVAR, IV, sign restriction, bootstrap and local projection code |
| R interface reviewer       | Checks the R wrappers, plots and exported functions                                                          |
| Check runner               | Compiles the package and runs the tests and diagnostics                                                      |
| Econometrics checker       | Checks methods against the published literature (papers, equations) and runs numerical checks               |

The reviewer, checker and check-runner agents cannot edit the code. When the agents disagree, the code and the reference output settle it, not either model.

### Human review

The author designs and reviews every function, one at a time. That covers inputs, outputs, defaults, speed and memory use. AI errors found during development are corrected by hand. Where tidyMacro deliberately differs from an original implementation, the documentation says so.

### Comparison with the original studies

- **Authors' code.** C++ ports are compared with the output of the original MATLAB and Stata code, such as the VAR Toolbox of Cesa-Bianchi and the authors' replication files. Stochastic methods, such as bootstraps and sign restrictions, are compared on their distributions rather than on single draws.
- **Published results.** The [replication gallery](https://tidymacro.netlify.app) re-estimates published studies with tidyMacro and sets the results against the papers:
  | Method                                     | Replicated study                                                                                                                |
  | ------------------------------------------ | ------------------------------------------------------------------------------------------------------------------------------- |
  | Short-run (recursive) restrictions         | Bloom (2009)                                                                                                                    |
  | Long-run and mixed restrictions            | Galí (1999); Beaudry and Portier (2014)                                                                                        |
  | External instruments (proxy SVAR)          | Känzig (2021)                                                                                                                  |
  | Noninvertible shocks                       | Forni, Gambetti and Ricco (2022), using the Gertler and Karadi (2015) instrument                                                |
  | Internal instruments; heteroskedasticity   | Känzig (2021)                                                                                                                  |
  | Sign, narrative and sign + IV restrictions | Uhlig (2005); Antolín-Díaz and Rubio-Ramírez (2018); Arias, Caldara and Rubio-Ramírez (2019); Cesa-Bianchi and Sokol (2022) |
  | Local projections and LP-IV                | Jordà and Taylor (2025)                                                                                                        |
  | State-dependent local projections          | Tenreyro and Thwaites (2016)                                                                                                    |
  | Panel local projections                    | Mian, Sufi and Verner (2017)                                                                                                    |
  | LP difference-in-differences               | Dube, Girardi, Jordà and Taylor (2025)                                                                                         |
- **Test suite.** The testthat suite compares estimators with independent reference implementations, such as the Newey-West and cluster-robust standard errors. It also checks that results do not depend on the number of threads.
