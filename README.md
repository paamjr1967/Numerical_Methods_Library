# Numerical_Methods_Library

An advanced numerical calculator for phones and computers, written in Python. It contains the complete SLATEC 4.1 Common Mathematical Library: **1,441 routines converted from Fortran 77 to pure Python, 902 of them user-callable**. It also contains the GNU Scientific Library (GSL) 2.9: **4,872 functions converted from C to pure Python**, used through **812 forms**, 431 of which are functions that can also be typed in the calculator.

**Open it on the phone:** <https://paamjr1967.github.io/Numerical_Methods_Library/> (Android and iPhone, no installation)

- Menu that classifies the routines by function (GAMS classes): special functions, linear algebra, interpolation, nonlinear equations, optimization, quadrature, differential equations, transforms, approximation, statistics, sorting
- One form per routine with **all** its parameters, on-screen documentation of every input and output, and ready-to-run examples for 1,224 SLATEC routines and all GSL forms
- Added with GSL, among others: 62 random number generators and the distributions of probability, histograms, running and moving statistics, digital filters, wavelets, simulated annealing, Monte Carlo integration, Mathieu, Coulomb, Fermi–Dirac and elliptic functions, robust, regularized and nonlinear regression, sparse systems
- Functions typed as text or built in an equation editor, checked by a safe parser and compiled to Python
- Editable tables with copy and paste from spreadsheets
- Standard, fixed, scientific and engineering number formats
- 2D curves and rotating 3D surfaces
- Runs inside the phone browser, also without a connection; no data leave the device
- No dependency: the library uses only the Python standard library (NumPy is optional, for 851 short guided forms)

## Quick start

```sh
git clone https://github.com/paamjr1967/Numerical_Methods_Library.git
cd Numerical_Methods_Library
python src/server.py            # opens http://127.0.0.1:8765
```

See the [user manual](docs/MANUAL.md).

## Validation

| Check | Result |
|---|---|
| Original SLATEC self-checking programs, converted and run in Python | 54 of 54 pass |
| Routines compared directly with the original Fortran code compiled with gfortran | 826 |
| ... with bit-for-bit identical results | 821 |
| ... remaining five, largest relative difference | below 1e-15 |
| Routines executed by the checks, the examples and the comparison cases | 1,361 of 1,441 |
| Original GSL test programs, converted and run in Python | all numerical checks pass (more than 90 million); 270 checks that write or read files do not apply |
| GSL functions of numbers compared directly with the C library compiled with gcc | 431, in 25,860 evaluations |
| ... evaluations with bit-for-bit identical results | 25,394 (98.2 %) |
| ... remaining evaluations, largest relative difference | 1.2e-13 |

Single-precision routines were compared with a reference build whose `REAL` type has 64 bits, because Python numbers have 64 bits. The 80 routines that were not executed are internal ones, except for four readers of sparse-matrix files (DBHIN, DTIN, SBHIN and STIN).

```sh
pip install -r requirements.txt
python -m unittest discover -s tests
```

### What was not converted from GSL

Versions of the same functions for other C storage types (`float`, `long double`, `char`, `short` and similar, since Python numbers have 64 bits), reading and writing of files, n-tuples and the control of the floating-point processor. The binary search trees were rewritten as ordered lists. Low-level functions, such as those that allocate a vector, are available from Python but have no form of their own. The original test programs were run without the parts that use those types or files.

## Contents

| Path | Contents |
|---|---|
| `src/nmlib/routines` | the 1,441 translated routines, one per file |
| `src/nmlib/checks` | the original self-checking programs, translated |
| `src/nmlib/engine.py` | generic call of any routine from named values |
| `src/nmlib/expr.py`, `latex.py` | expression parser and equation-editor conversion |
| `src/nmlib/data` | signatures, documentation, examples and classification |
| `src/nmlib/gsl` | the translated GNU Scientific Library, with the folder structure of the original |
| `src/nmlib/gslrun.py`, `gslforms.py` | use of the GSL functions from named values, and their forms |
| `src/nml.py` and the modules beside it | short guided forms |
| `src/api.py`, `src/server.py`, `src/web` | interface |
| `tools/translator` | the Fortran 77 to Python translator |
| `tools/gsl` | the C to Python translator and the comparison with the compiled GSL |
| `tools/validation` | comparison with compiled Fortran |
| `tests` | test suite |

To repeat the translation, obtain the SLATEC sources (`src`, `chk`, `toc`, `gams`) and run, in `tools/translator`, `SLATEC_HOME=/path/to/slatec python translate.py` and then `python make_catalog.py`. To repeat the translation of GSL, unpack `gsl-2.9.tar.gz` and run `GSL_HOME=/path/to/gsl-2.9 GSL_WORK=/path/to/work sh tools/gsl/translate.sh` (Linux with gcc and `pip install pycparser`). After any change in `src`, run `python tools/build_web.py` to refresh the phone version.

## Licence

The repository has two parts:

| Part | Licence |
|---|---|
| The program, the interface, the translators and the routines converted from SLATEC (which is in the public domain) | MIT, see [LICENSE](LICENSE) |
| The part converted from the GNU Scientific Library: `src/nmlib/gsl`, `src/nmlib/gslrun.py`, `src/nmlib/gslforms.py`, `src/nmlib/data/gsl*.json`, `tools/gsl`, `tests/test_gsl.py`, `tests/gsl_reference.json` | GNU General Public License, version 3 or later, see [LICENSE-GPL-3.0.txt](LICENSE-GPL-3.0.txt) |

The two licences are compatible. Anyone may run every routine, on the phone or on a computer, for any purpose. Whoever redistributes the complete program, including `src/web/app.zip`, must follow the GPL for the whole. The program also works without the files of the second part; without them it can be redistributed under the MIT licence alone (delete them and run `python tools/build_web.py`).

Other components are listed in [THIRD_PARTY.md](THIRD_PARTY.md).

## Authors

Gabriel Mendonça Almeida Magalhães, Pedro Henrique Mendonça Almeida Magalhães, Ana Laura Mendonça Almeida Magalhães and Pedro Américo Almeida Magalhães Júnior (pamerico@pucminas.br). Pontifícia Universidade Católica de Minas Gerais and Universidade Federal de Minas Gerais, Brazil.
