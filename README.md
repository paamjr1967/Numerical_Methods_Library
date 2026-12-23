# Numerical_Methods_Library

An advanced numerical calculator for phones and computers, written in Python. It contains the complete SLATEC 4.1 Common Mathematical Library: **1,441 routines converted from Fortran 77 to pure Python, 902 of them user-callable**.

**Open it on the phone:** <https://paamjr1967.github.io/Numerical_Methods_Library/> (Android and iPhone, no installation)

- Menu that classifies the routines by function (GAMS classes): special functions, linear algebra, interpolation, nonlinear equations, optimization, quadrature, differential equations, transforms, approximation, statistics, sorting
- One form per routine with **all** its parameters, on-screen documentation of every input and output, and ready-to-run examples for 1,224 routines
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

Single-precision routines were compared with a reference build whose `REAL` type has 64 bits, because Python numbers have 64 bits. The 80 routines that were not executed are internal ones, except for four readers of sparse-matrix files (DBHIN, DTIN, SBHIN and STIN).

```sh
pip install -r requirements.txt
python -m unittest discover -s tests
```

## Contents

| Path | Contents |
|---|---|
| `src/nmlib/routines` | the 1,441 translated routines, one per file |
| `src/nmlib/checks` | the original self-checking programs, translated |
| `src/nmlib/engine.py` | generic call of any routine from named values |
| `src/nmlib/expr.py`, `latex.py` | expression parser and equation-editor conversion |
| `src/nmlib/data` | signatures, documentation, examples and classification |
| `src/nml.py` and the modules beside it | short guided forms |
| `src/api.py`, `src/server.py`, `src/web` | interface |
| `tools/translator` | the Fortran 77 to Python translator |
| `tools/validation` | comparison with compiled Fortran |
| `tests` | test suite |

To repeat the translation, obtain the SLATEC sources (`src`, `chk`, `toc`, `gams`) and run, in `tools/translator`, `SLATEC_HOME=/path/to/slatec python translate.py` and then `python make_catalog.py`. After any change in `src`, run `python tools/build_web.py` to refresh the phone version.

## Licence

MIT, see [LICENSE](LICENSE). SLATEC is in the public domain. Other components are listed in [THIRD_PARTY.md](THIRD_PARTY.md).

## Authors

Gabriel Mendonça Almeida Magalhães, Pedro Henrique Mendonça Almeida Magalhães, Ana Laura Mendonça Almeida Magalhães and Pedro Américo Almeida Magalhães Júnior (pamerico@pucminas.br). Pontifícia Universidade Católica de Minas Gerais and Universidade Federal de Minas Gerais, Brazil.
