# Third-party material

| Component | Location | Licence |
|---|---|---|
| SLATEC Common Mathematical Library 4.1 (source of the translated routines and of their documentation) | `src/nmlib/routines`, `src/nmlib/checks`, `src/nmlib/data` | Public domain (work sponsored by the United States Government), https://netlib.org/slatec/ |
| GNU Scientific Library 2.9 (source of the translated functions, of the comments shown as documentation and of the test values) | `src/nmlib/gsl`, `src/nmlib/data/gsl*.json`, `tests/gsl_reference.json` | GPL-3.0-or-later, see `LICENSE-GPL-3.0.txt`; authors in `src/nmlib/gsl/AUTHORS`; https://www.gnu.org/software/gsl/ |
| Boost.Math 1.93.0 (source of the translated functions and of the test values) | `src/nmlib/boost`, `tests/boost_reference.json` | Boost Software License 1.0, see `src/nmlib/boost/LICENSE_1_0.txt`; authors in the heading of each file; https://github.com/boostorg/math |
| mpmath 1.4.1 (elementary and special functions of the numerical types other than binary64) | `src/mpmath` | BSD 3-Clause, see `src/mpmath/LICENSE`; https://github.com/mpmath/mpmath |
| Pyodide 314.0.8 (Python for the browser) | `src/web/pyodide` | MPL-2.0, https://github.com/pyodide/pyodide |
| MathLive 0.111.4 (equation input component) | `src/web/vendor` | MIT, see `src/web/vendor/MATHLIVE_LICENSE.txt` |

The authors of each original routine are credited in its documentation, which the program shows on screen.
