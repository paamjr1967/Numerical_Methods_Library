# Numerical_Methods_Library

An advanced numerical calculator for phones and computers, written in Python. It contains the complete SLATEC 4.1 Common Mathematical Library: **1,441 routines converted from Fortran 77 to pure Python, 902 of them user-callable**. It also contains the GNU Scientific Library (GSL) 2.9: **4,872 functions converted from C to pure Python**, used through **812 forms**, 431 of which are functions that can also be typed in the calculator, and Boost.Math 1.93.0: **4,268 functions converted from C++ to pure Python**, used through **645 forms**, 543 of which can also be typed in the calculator.

**Open it on the phone:** <https://paamjr1967.github.io/Numerical_Methods_Library/> (Android and iPhone, no installation)

- **Eight numerical types of the standard IEEE 754** for the real numbers: binary16, binary32, binary64 (default), binary128, binary256, decimal32, decimal64 and decimal128, chosen in the bar at the top. The complete library, the calculator, the typed functions and the plots work in the chosen type, from 3 to 71 significant digits
- Menu that classifies the routines by function (GAMS classes): special functions, linear algebra, interpolation, nonlinear equations, optimization, quadrature, differential equations, transforms, approximation, statistics, sorting
- One form per routine with **all** its parameters, on-screen documentation of every input and output, and ready-to-run examples for 1,224 SLATEC routines and all GSL and Boost.Math forms
- Added with GSL, among others: 62 random number generators and the distributions of probability, histograms, running and moving statistics, digital filters, wavelets, simulated annealing, Monte Carlo integration, Mathieu, Coulomb, Fermi–Dirac and elliptic functions, robust, regularized and nonlinear regression, sparse systems
- Added with Boost.Math, among others: 40 probability distributions with density, cumulative, quantile, hazard and properties; Lambert W, Owens T, Jacobi theta, hypergeometric pFq and Daubechies functions; double-exponential, Ooura and complex quadrature; TOMS 748, Halley and Schröder roots; differential evolution, jSO, CMA-ES and L-BFGS optimization; makima, pchip, Hermite, B-spline, Catmull-Rom and Bézier interpolation; symplectic integration; quaternions and octonions; confidence limits and sample sizes
- Screens designed for the phone: each equation is shown in mathematical notation and opens in the equation editor with a tap, lists that belong together are typed side by side, and results appear as values, tables and graphs that are copied with a tap
- Table and graph of every function of numbers while one of its arguments varies
- Functions typed as text or built in an equation editor, checked by a safe parser and compiled to Python
- Editable tables with copy and paste from spreadsheets
- Standard, fixed, scientific and engineering number formats
- 2D curves and rotating 3D surfaces
- Runs inside the phone browser, also without a connection; no data leave the device
- No dependency to install: the library uses the Python standard library and mpmath, which is included (NumPy is optional, for 851 short guided forms)

## Numerical types

| Type | Significant digits | Largest number | Type | Significant digits | Largest number |
|---|---|---|---|---|---|
| binary16 | 3 | 6.6e4 | decimal32 | 7 | 9.9e96 |
| binary32 | 7 | 3.4e38 | decimal64 | 16 | 9.9e384 |
| **binary64** | 16 | 1.8e308 | decimal128 | 34 | 9.9e6144 |
| binary128 | 34 | 1.2e4932 | | | |
| binary256 | 71 | 1.6e78913 | | | |

Every operation is rounded once, to nearest with ties to even. The constants of the methods have the digits of the original Fortran, C and C++ sources, and the machine constants and tolerances follow the type. When a method has fewer digits than the type, the program completes the functions of its high-precision list with mpmath or shows how many digits are reliable. In binary16, binary32 and decimal32 the special functions, the distributions and the random numbers are calculated in binary64 and rounded once. The results in binary64 are the same as before. Details are in [section 3 of the manual](docs/MANUAL.md#3-numerical-type-of-the-real-numbers).

```python
from nmlib import precision
precision.engine('binary128').call('dgamma', dict(X='0.5'))      # 1.7724538509055160272981674833411452
```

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
| Boost.Math functions of numbers compared directly with the C++ library compiled with g++ | 543, in 325,800 evaluations |
| ... evaluations with bit-for-bit identical results | 325,799; the other differs by 3.1e-16 |
| Boost.Math distribution and problem forms compared with the C++ library | 102, in 1,314 cases; 97 forms identical bit for bit |
| ... the other five | four use the `long double` type in C++ (below 1e-11); CMA-ES may order equal costs differently |
| Arithmetic of the eight numerical types compared with GMP, MPFR and the decimal module: four operations, square root and 23 functions | 1,115,000 results, all identical |
| The 2,681 forms with example, run in the other seven types | completed: all in decimal64, binary128 and decimal128; 2,679 in binary256; 2,672 in binary32 and in decimal32; 2,615 in binary16. The others need more time, digits or range, and give a message |
| The same forms in binary64 | results identical to those of the program before the numerical types were added |
| Special functions evaluated in binary128 and confirmed with mpmath in all their digits | 474 |

Single-precision routines were compared with a reference build whose `REAL` type has 64 bits, like the default type of the program. The 80 routines that were not executed are internal ones, except for four readers of sparse-matrix files (DBHIN, DTIN, SBHIN and STIN).

```sh
pip install -r requirements.txt
python -m unittest discover -s tests
```

### What was not converted from GSL

Versions of the same functions for other C storage types (`float`, `long double`, `char`, `short` and similar, since the numerical type is chosen when the program runs), reading and writing of files, n-tuples and the control of the floating-point processor. The binary search trees were rewritten as ordered lists. Low-level functions, such as those that allocate a vector, are available from Python but have no form of their own. The original test programs were run without the parts that use those types or files.

### What was not converted from Boost.Math

Versions of the same functions for `float`, `long double`, 128-bit and multiprecision types, since the numerical type is chosen when the program runs; the C and TR1 interfaces and the compile-time (`ccmath`) copies of the same functions; automatic differentiation, whose number types have no equivalent for a typed function (finite differences and the complex step are available); the multithreaded Monte Carlo integrator (GSL offers three Monte Carlo methods); ULP plots, colour maps and code for graphics processors. The prime sieve and the small matrix operations that CMA-ES takes from the Eigen library were rewritten. Threads run one after the other.

## Contents

| Path | Contents |
|---|---|
| `src/nmlib/routines` | the 1,441 translated routines, one per file |
| `src/nmlib/checks` | the original self-checking programs, translated |
| `src/nmlib/engine.py` | generic call of any routine from named values |
| `src/nmlib/expr.py`, `latex.py` | expression parser and equation-editor conversion |
| `src/nmlib/fpa.py` | arithmetic, functions and encoding of the eight IEEE 754 types |
| `src/nmlib/precision.py`, `highprec.py` | the library in any numerical type; special functions beyond 16 digits |
| `src/mpmath` | mpmath 1.4.1, unchanged except for its tests, which were left out |
| `src/nmlib/data` | signatures, documentation, examples and classification |
| `src/nmlib/gsl` | the translated GNU Scientific Library, with the folder structure of the original |
| `src/nmlib/gslrun.py`, `gslforms.py` | use of the GSL functions from named values, and their forms |
| `src/nmlib/boost` | the translated Boost.Math, with the folder structure of the original |
| `src/nmlib/boostrun.py` | use of the Boost.Math functions from named values |
| `src/nml.py` and the modules beside it | short guided forms |
| `src/api.py`, `src/server.py`, `src/web` | interface |
| `tools/translator` | the Fortran 77 to Python translator |
| `tools/gsl` | the C to Python translator and the comparison with the compiled GSL |
| `tools/boost` | the C++ to Python translator and the comparison with the compiled Boost.Math |
| `tools/precision` | recovery of the digits of the constants and comparison of the arithmetic with GMP and MPFR (`pip install gmpy2`) |
| `tools/validation` | comparison with compiled Fortran |
| `tests` | test suite |

To repeat the translation, obtain the SLATEC sources (`src`, `chk`, `toc`, `gams`) and run, in `tools/translator`, `SLATEC_HOME=/path/to/slatec python translate.py` and then `python make_catalog.py`. To repeat the translation of GSL, unpack `gsl-2.9.tar.gz` and run `GSL_HOME=/path/to/gsl-2.9 GSL_WORK=/path/to/work sh tools/gsl/translate.sh` (Linux with gcc and `pip install pycparser`). To repeat the translation of Boost.Math, run `BOOST_HOME=/path/to/math-boost-1.93.0 BOOST_WORK=/path/to/work sh tools/boost/translate.sh compare` (Linux with g++ and Clang 18). To recover the constants again, run `python tools/precision/make_constants.py SLATEC_folder GSL_folder BOOST_folder/include/boost/math`. After any change in `src`, run `python tools/build_web.py` to refresh the phone version.

## Licence

The program is distributed under the MIT License. It contains two converted libraries and mpmath, which keep the licence of their authors:

| Part | Licence |
|---|---|
| The program, the interface, the translators and the routines converted from SLATEC (which is in the public domain) | MIT, see [LICENSE](LICENSE) |
| The part converted from Boost.Math: `src/nmlib/boost` | Boost Software License 1.0, see [LICENSE_1_0.txt](src/nmlib/boost/LICENSE_1_0.txt) |
| mpmath: `src/mpmath` | BSD 3-Clause, see [LICENSE](src/mpmath/LICENSE) |
| The part converted from the GNU Scientific Library: `src/nmlib/gsl`, `src/nmlib/gslrun.py`, `src/nmlib/gslforms.py`, `src/nmlib/data/gsl*.json`, `tools/gsl`, `tests/test_gsl.py`, `tests/gsl_reference.json` | GNU General Public License, version 3 or later, see [LICENSE-GPL-3.0.txt](LICENSE-GPL-3.0.txt) |

The MIT, Boost and BSD licences are permissive and ask only that their notices be kept. They are compatible with the GPL. Anyone may run every routine, on the phone or on a computer, for any purpose. Whoever redistributes the complete program, including `src/web/app.zip`, must follow the GPL for the whole. The program also works without the files converted from GSL; without them it can be redistributed under the MIT, Boost and BSD licences alone (delete them and run `python tools/build_web.py`).

Other components are listed in [THIRD_PARTY.md](THIRD_PARTY.md).

## Authors

Gabriel Mendonça Almeida Magalhães, Pedro Henrique Mendonça Almeida Magalhães, Ana Laura Mendonça Almeida Magalhães and Pedro Américo Almeida Magalhães Júnior (pamerico@pucminas.br). Pontifícia Universidade Católica de Minas Gerais and Universidade Federal de Minas Gerais, Brazil.
