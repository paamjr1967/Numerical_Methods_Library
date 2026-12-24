# User manual

Numerical_Methods_Library is an advanced numerical calculator. It contains the 1,441 routines of the SLATEC 4.1 library, converted from Fortran 77 to Python, the GNU Scientific Library (GSL) 2.9, converted from C to Python and used through 812 forms, a menu that groups them by function, an equation editor, editable tables and 2D and 3D graphs.

## 1. Starting the program

**On an Android phone or an iPhone (nothing to install)**

1. Open <https://paamjr1967.github.io/Numerical_Methods_Library/> in Chrome (Android) or Safari (iPhone).
2. Wait for the text *2253 routines* under the title. The first start downloads about 19 MB.
3. To keep an icon on the phone, use *Add to Home screen* (Chrome menu ⋮) or *Share › Add to Home Screen* (Safari). After the first start the program also works without a connection. Only the guided forms need a connection the first time they run, because they download NumPy.

All calculations run inside the phone. No data are sent anywhere.

**On a computer, or in a Python application on the phone**

```sh
git clone https://github.com/paamjr1967/Numerical_Methods_Library.git
cd Numerical_Methods_Library
python src/server.py
```

The browser opens at `http://127.0.0.1:8765`. Python 3.11 or later is enough; NumPy is needed only for the guided forms (`pip install -r requirements.txt`).

## 2. Calculator

Type an expression and press **=**.

| To obtain | Type |
|---|---|
| Powers, roots | `2^10`, `sqrt(2)`, `27^(1/3)` |
| Functions | `sin(pi/3)`, `ln(5)`, `log10(5)`, `log(8, 2)`, `gamma(4.5)`, `erf(0.3)` |
| Complex numbers | `sqrt(complex(-4, 3))` |
| Variables | `a = 6.02e23`, then `a/2`. `ans` is the last result |
| Definite integral | `integral(exp(-x^2), x, 0, inf)` |
| Sum and product | `sum(1/k^2, k, 1, 1000)`, `prod(k, k, 1, 10)` |
| Derivative at a point | `diff(sin(x), x, 1)` |
| Root between two limits | `solve(cos(x) - x, x, 0, 1)` |
| Library functions | `dbesj0(2.5)`, `dgamma(0.5)`, `de1(1)` and every other function that takes only numbers |
| GSL functions | `gsl_sf_zeta(3)`, `gsl_cdf_ugaussian_P(1.96)`, `gsl_sf_bessel_J0(2.5)`. Capitals matter in these names: `gsl_sf_bessel_J0` is the cylindrical and `gsl_sf_bessel_j0` the spherical Bessel function |

Angles are in radians; `rad(30)` and `deg(x)` convert. The key **√x** opens the equation editor. Tap an earlier line to use it again.

## 3. Library

1. Tap **Library**. Open a class (A to Z) or search by name or purpose, for example `DGEFS` or `spline`.
2. Tap a routine. Every parameter has its own field.
3. **Load example** fills the form with data that work. 884 of the 902 user-callable routines have an example.
4. Change the values and tap **Calculate**.
5. **Documentation** shows the role, type and size of each argument, the description written by the original authors, the references and the routines called.
6. **Guided form**, when present, is a shorter form with the usual options already chosen.

The list beside *Hide auxiliary routines* shows all libraries, only SLATEC or only GSL.

Clear *Hide auxiliary routines* to see the 539 internal routines.

### Numbers
The bar above the keyboard changes the sign, adds a power of ten and adds the imaginary unit. Complex values are written as `1.5-2i`. A field also accepts an expression, such as `pi/2`.

### Tables
Vectors and matrices are typed in tables. *+ Row* and *+ Col* change the size. A range copied from a spreadsheet is pasted with **Ctrl+V** in the first cell or with the *Paste* button; **Ctrl+C** or *Copy* takes it back. *Text* shows the table as plain text. Empty cells are zero.

### Functions and equations
When the routine needs one value, type one expression, for example `exp(-x^2)`. When it needs several, type one assignment per line. Subscripts start at 1.

```
fvec[1] = x[1]^2 + x[2]^2 - 4
fvec[2] = x[1]*x[2] - 1
```

Conditions and loops are accepted: `x^2 if x > 0 else 0`, and

```
for i in range(1, n+1):
    fvec[i] = x[i]^2 - i
```

The key **√x** opens the equation editor on the line that holds the cursor. Fractions, powers, subscripts, roots, integrals and sums are inserted with the templates. *Insert* writes the equation as text, and the preview below the field shows it in mathematical notation.

### GSL forms
Names that begin with `gsl_` belong to the GNU Scientific Library. One form runs a complete problem, so there are no work areas or dimension arguments. The method is chosen in a list, for example `rk8pd` or `rkf45` in `gsl_odeiv2_driver`. Fields marked *optional* may stay empty. All GSL forms have an example. *Documentation* shows the arguments, the functions of the library that are used and the comments of their authors; the complete theory is in the [GSL reference manual](https://www.gnu.org/software/gsl/doc/html/).

| Problem | Form |
|---|---|
| Linear system, eigenvalues | `gsl_linalg_LU_solve`, `gsl_eigen_symmv` |
| Integral | `gsl_integration_qags`, `gsl_monte_integrate` |
| Differential equations | `gsl_odeiv2_driver`, `gsl_odeiv2_driver_implicit` (stiff) |
| Root, minimum | `gsl_root_fsolver`, `gsl_multiroot_fsolver`, `gsl_min_fminimizer` |
| Regression | `gsl_fit_linear`, `gsl_multifit_linear`, `gsl_multifit_robust`, `gsl_multifit_nlinear` |

### Dimension arguments
`LDA`, `LDB`, `NM` and similar arguments are the number of rows of the table. `INCX` and `INCY` are the steps between elements, usually 1. `LENW`, `LWA` and `LIW` are sizes of work areas; the documentation gives the minimum.

## 4. Results
Numbers come first, then tables. Each table can be copied, saved as CSV or drawn. The list above the results changes the number format: standard, fixed decimal places, scientific or engineering. The format changes only what is shown. Many routines return an error indicator (`INFO`, `IERR`, `IFLAG`); its values are explained in the documentation. Messages from the routine appear at the end.

## 5. Plot
*2D curves* draws one or more functions of `x`, one per line, or a parametric curve `(cos(3*t), sin(2*t))`. Drag to move, pinch to zoom, tap to read values, double tap to reset. *3D surface* draws `z = f(x, y)`; drag to rotate.

## 6. Use from Python

```python
import sys; sys.path.insert(0, 'src')
from nmlib import engine

r = engine.call('dqags', dict(F='log(x)/sqrt(x)', A=0, B=1, EPSABS=0, EPSREL=1e-10, LIMIT=100, LENW=400))
print({o['n']: o['v'] for o in r['outputs'] if o['k'] == 's'})
```

The GSL functions are called in the same way, or directly with the names and the order of arguments of the C library:

```python
r = engine.call('gsl_linalg_LU_solve', dict(A=[[4, 1], [2, 3]], b=[[1], [2]]))
from nmlib.gslrun import g
g.gsl_sf_gamma(4.5)
```

The translated routine can also be called directly. Each argument is a pair *(list, offset)*, which reproduces the Fortran call by reference:

```python
from nmlib.routines.ddot import ddot
ddot(([3], 0), ([1.0, 2.0, 3.0], 0), ([1], 0), ([4.0, 5.0, 6.0], 0), ([1], 0))   # 32.0
```

## 7. Limits
- Calculations use 64-bit numbers. Single-precision routines also run in 64 bits but keep their original single-precision tolerances, so prefer the double-precision version (names that begin with D) when it exists.
- Pure Python is slower than compiled code. Dense systems of about 100 unknowns are immediate; systems with thousands of unknowns are not practical.
- A calculation that takes too long can be ended with **Stop**.
- The local server has no password. Use `--host 0.0.0.0` only on a trusted private network.
- Results must be checked before they are used in engineering decisions.

## 8. Licence
MIT for the program and the SLATEC part; GNU General Public License, version 3 or later, for the part converted from GSL. Every user may run all routines. See the [README](../README.md#licence).
