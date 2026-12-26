# User manual

Numerical_Methods_Library is an advanced numerical calculator. It contains the 1,441 routines of the SLATEC 4.1 library, converted from Fortran 77 to Python, the GNU Scientific Library (GSL) 2.9, converted from C to Python and used through 812 forms, Boost.Math 1.93.0, converted from C++ to Python and used through 645 forms, a menu that groups them by function, an equation editor, editable tables and 2D and 3D graphs. The real numbers can have any of eight types of the standard IEEE 754, from binary16 to binary256 and from decimal32 to decimal128; the default is binary64.

## 1. Starting the program

**On an Android phone or an iPhone (nothing to install)**

1. Open <https://paamjr1967.github.io/Numerical_Methods_Library/> in Chrome (Android) or Safari (iPhone).
2. Wait for the text *2898 routines* under the title. The first start downloads about 20 MB.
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
| Complex numbers | `sqrt(-4 + 3i)`, `exp(i*pi)` |
| Variables | `a = 6.02e23`, then `a/2`. `ans` is the last result |
| Definite integral | `integral(exp(-x^2), x, 0, inf)` |
| Sum and product | `sum(1/k^2, k, 1, 1000)`, `prod(k, k, 1, 10)` |
| Derivative at a point | `diff(sin(x), x, 1)` |
| Root between two limits | `solve(cos(x) - x, x, 0, 1)` |
| Library functions | `dbesj0(2.5)`, `dgamma(0.5)`, `de1(1)` and every other function that takes only numbers |
| GSL functions | `gsl_sf_zeta(3)`, `gsl_cdf_ugaussian_P(1.96)`, `gsl_sf_bessel_J0(2.5)`. Capitals matter in these names: `gsl_sf_bessel_J0` is the cylindrical and `gsl_sf_bessel_j0` the spherical Bessel function |
| Boost.Math functions | `boost_lambert_w0(1)`, `boost_normal_quantile(0.975, 0, 1)` |

Angles are in radians; `rad(30)` and `deg(x)` convert. The key **√x** opens the equation editor. Tap an earlier line to use it again.

## 3. Numerical type of the real numbers

All real numbers follow the standard IEEE 754. The list **real** in the bar at the top chooses their type, and the choice is valid for the calculator, the library, the tables and the plots. **Settings** shows the same choice with the number of digits and the range of each type. The default is **binary64**, the usual double precision.

| Type | Radix | Bits | Significant digits | Largest number | Smallest normal number | Distance from 1 to the next number |
|---|---|---|---|---|---|---|
| binary16 | 2 | 16 | 3 | 65504 | 6.1e-5 | 9.8e-4 |
| binary32 | 2 | 32 | 7 | 3.4e38 | 1.2e-38 | 1.2e-7 |
| **binary64** (default) | 2 | 64 | 16 | 1.8e308 | 2.2e-308 | 2.2e-16 |
| binary128 | 2 | 128 | 34 | 1.2e4932 | 3.4e-4932 | 1.9e-34 |
| binary256 | 2 | 256 | 71 | 1.6e78913 | 2.5e-78913 | 9.1e-72 |
| decimal32 | 10 | 32 | 7 | 9.999999e96 | 1e-95 | 1e-6 |
| decimal64 | 10 | 64 | 16 | 9.99…e384 | 1e-383 | 1e-15 |
| decimal128 | 10 | 128 | 34 | 9.99…e6144 | 1e-6143 | 1e-33 |

### Which one to choose

- **binary64** for ordinary work. It is by far the fastest.
- **binary128, binary256 or decimal128** for ill-conditioned problems, for reference values, or to see whether a result depends on rounding: calculate again with more digits and compare.
- **decimal32, decimal64 or decimal128** when the data are decimal, as in accounting. They store 0.1 exactly, so `0.1+0.2` is 0.3.
- **binary16 and binary32** to study rounding errors, or to foresee the behaviour of a program that will run with few bits.

Example: `0.1+0.2` gives 0.2998 in binary16, 0.30000000000000004 in binary64, 0.30000000000000000000000000000000004 in binary128 and 0.3 in the decimal types.

### What changes with the type

- What is typed is read directly in the chosen type, with all its digits. `1/3` is calculated in it.
- Each addition, subtraction, multiplication, division and square root of every routine is rounded once, to nearest with ties to even. The user functions and the equations follow the same rule.
- The constants of the methods are taken from the original Fortran, C and C++ sources with all the digits that were published there. Constants of mathematics, small fractions and the nodes of the Gauss and Gauss–Kronrod rules have at least 75 digits.
- The constants that describe the machine (`D1MACH`, `R1MACH`, `I1MACH`, `GSL_DBL_EPSILON`, `std::numeric_limits`) take the values of the chosen type, so the stopping tests and the smallest tolerances adapt to it.
- The complex numbers are pairs of numbers of the chosen type. Integers do not change.

### Reliable digits

Some special functions use approximations that their authors made for 16 digits, or up to 32 digits in SLATEC. In binary128, binary256 and decimal128 the program

1. calculates again, with mpmath, the functions of its list of high precision, 474 functions of the three libraries. The new value is used only when it agrees with the value of the translated routine;
2. refines the quantiles of the continuous distributions with Newton steps;
3. shows the number of reliable digits beside the type of the result, and a message, when a method still has fewer digits than the type.

In binary16, binary32 and decimal32 the special functions, the distributions and the random numbers are calculated in binary64 and rounded once, because their inner steps need more digits or a wider range. A message says so. Linear algebra, integration, differential equations, roots, optimization and the other methods run completely in the chosen type.

### Encoding

*IEEE 754 encoding*, below the results, shows how each number is stored, in hexadecimal. *Settings › How a number is stored* shows the same number in the eight types. The decimal types use the binary integer encoding.

### Points to consider

- The types other than binary64 are calculated by software, and are about 10 to 100 times slower. The first calculation in each type takes a little longer, because the routines are prepared for it. **Stop** ends a long calculation.
- A tolerance smaller than the type can reach is increased to 64 times the distance from 1 to the next number (6.2e-2 in binary16, 7.6e-6 in binary32, 6.4e-5 in decimal32), and a message says so.
- A number outside the range of the type is refused, with a message. This is common in binary16, whose largest number is 65504.
- A published coefficient of the routine QK15W, used only in its error estimate, has a misprint in the original. The types other than binary64 use the correct value.
- The quick solvers always use binary64, because they use NumPy. The complete form of each method uses the chosen type.

## 4. Library

1. Tap **Library**. Open a class (A to Z) or search by name or purpose, for example `DGEFS` or `spline`.
2. Tap a routine. Every parameter has its own field.
3. The form opens with an example. **Clear** empties it and **Load example** brings the example back. 884 of the 902 user-callable routines have an example.
4. Change the values and tap **Calculate**.
5. **Documentation** shows the role, type and size of each argument, the description written by the original authors, the references and the routines called.
6. **Guided form**, when present, is a shorter form with the usual options already chosen.

The list beside *Hide auxiliary routines* shows all libraries, only SLATEC, only GSL or only Boost.Math. The last forms that were used appear under *Recent*.

Clear *Hide auxiliary routines* to see the 539 internal routines.

### Numbers
The bar above the keyboard changes the sign, adds a power of ten and adds the imaginary unit. Complex values are written as `1.5-2i`. A field also accepts an expression, such as `pi/2`.

### Tables
A list of numbers is a grid of cells; *+ Value* adds one and *Sequence* fills it with equally spaced values. Lists that belong together, such as `x` and `y`, are the columns of one table. Matrices are typed in tables, and *+ Row* and *+ Col* change the size. A range copied from a spreadsheet is pasted with **Ctrl+V** in the first cell or with the *Paste* button; **Ctrl+C** or *Copy* takes it back. *Text* shows the table as plain text. In the SLATEC forms and in matrices, empty cells are zero; in the other lists an empty cell between two values is an error.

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

Each equation is shown in mathematical notation. Tap it to change it in the equation editor. *+ Equation* or *+ Line* adds another one, **×** deletes a line and *Text* shows all the lines as text. The editor has a key for each variable of the function, such as x₁ and x₂, and templates for fractions, powers, subscripts, roots, integrals and sums. *Insert* returns to the form. In functions of a complex variable, `i` is the imaginary unit.

### GSL forms
Names that begin with `gsl_` belong to the GNU Scientific Library. One form runs a complete problem, so there are no work areas or dimension arguments. The method is chosen in a list, for example `rk8pd` or `rkf45` in `gsl_odeiv2_driver`. Fields marked *optional* may stay empty. All GSL forms have an example. *Documentation* shows the arguments, the functions of the library that are used and the comments of their authors; the complete theory is in the [GSL reference manual](https://www.gnu.org/software/gsl/doc/html/).

| Problem | Form |
|---|---|
| Linear system, eigenvalues | `gsl_linalg_LU_solve`, `gsl_eigen_symmv` |
| Integral | `gsl_integration_qags`, `gsl_monte_integrate` |
| Differential equations | `gsl_odeiv2_driver`, `gsl_odeiv2_driver_implicit` (stiff) |
| Root, minimum | `gsl_root_fsolver`, `gsl_multiroot_fsolver`, `gsl_min_fminimizer` |
| Regression | `gsl_fit_linear`, `gsl_multifit_linear`, `gsl_multifit_robust`, `gsl_multifit_nlinear` |

### Boost.Math forms
Names that begin with `boost_` belong to Boost.Math. All have an example.

| Problem | Form |
|---|---|
| Integral, infinite limits accepted | `boost_quad_tanh_sinh`, `boost_quad_gauss_kronrod`, `boost_quad_rectangle` (two variables), `boost_quad_complex_line` |
| Root | `boost_root_bracket`, `boost_root_derivatives`, `boost_polynomial_roots` |
| Minimum with any number of variables | `boost_minimum_global`, `boost_minimum_gradient` |
| Interpolation | `boost_interpolate`, `boost_interpolate_uniform`, `boost_curve_through_points` |
| Hamiltonian system | `boost_hamiltonian` |
| Distribution: properties, table and curve | `boost_normal_distribution`, `boost_weibull_distribution` and 38 more |
| Statistics | `boost_statistics`, `boost_correlation`, `boost_mean_test`, `boost_probability_limits`, `boost_sample_size` |

The complete theory is in the [Boost.Math manual](https://www.boost.org/doc/libs/latest/libs/math/doc/html/index.html).

### Dimension arguments
`LDA`, `LDB`, `NM` and similar arguments are the number of rows of the table. `INCX` and `INCY` are the steps between elements, usually 1. `LENW`, `LWA` and `LIW` are sizes of work areas; the documentation gives the minimum.

## 5. Results
Numbers come first, then graphs and tables. Tap a number to copy it with all its digits. *Copy all* takes every result and *Use in the calculator* stores the first one as `ans`. Below the results of a function of numbers, *Table and graph of the function* shows its values while one argument varies. Each table can be copied, saved as CSV or drawn. The list above the results changes the number format: standard, fixed decimal places, scientific or engineering. The format changes only what is shown. Many routines return an error indicator (`INFO`, `IERR`, `IFLAG`); its values are explained in the documentation. Messages from the routine appear at the end.

## 6. Plot
*2D curves* draws one or more functions of `x`, one per line, or a parametric curve `(cos(3*t), sin(2*t))`. Drag to move, pinch to zoom, tap to read values, double tap to reset. The values are calculated in the chosen numerical type. *3D surface* draws `z = f(x, y)`; drag to rotate.

## 7. Use from Python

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

The Boost.Math functions receive numbers, lists and Python functions:

```python
from nmlib.boost import api
api.boost_tgamma(4.5)
api.boost_quad_tanh_sinh(lambda x: 1/(1 + x*x), float('-inf'), float('inf'), 1e-9)      # integral, error, L1 norm, levels
```

Any numerical type can be used. `precision.engine` returns the same engine for the type that is asked. Use text for decimal data, so that no digit is lost:

```python
from nmlib import precision
q = precision.engine('binary128')
r = q.call('dgefs', dict(A=[['4', '1'], ['2', '5']], LDA=2, N=2, V=[['0.1'], ['0.2']], ITASK=1, IND=0, WORK='', IWORK=''))
print(r['digits'], [str(x[0]) for o in r['outputs'] if o['n'] == 'V' for x in o['v']])
f = q.expr.compile_expr('integral(exp(-x^2), x, 0, a)', ['a'])
T = precision.real('binary128')                    # class of the real numbers
print(f(T('2.5')))
```

The arithmetic is also available alone, in `nmlib.fpa`, with operators, elementary functions, statistics, random numbers, complex numbers, matrices and the interchange encoding:

```python
from nmlib import fpa
x = fpa.decimal128('0.1') + fpa.decimal128('0.2')       # decimal128('0.3')
fpa.binary256('2')**fpa.binary256('0.5')                # 71 digits of the square root of 2
fpa.binary16('0.1').bits_hex()                          # '2e66'
fpa.binary32.from_hex('3dcccccd').fraction()            # Fraction(13421773, 134217728)
fpa.sqrt(fpa.binary128(-1)), fpa.binary128(1)/0          # nan and inf, as the standard prescribes
```

The translated SLATEC routine can also be called directly. Each argument is a pair *(list, offset)*, which reproduces the Fortran call by reference:

```python
from nmlib.routines.ddot import ddot
ddot(([3], 0), ([1.0, 2.0, 3.0], 0), ([1], 0), ([4.0, 5.0, 6.0], 0), ([1], 0))   # 32.0
```

## 8. Limits
- Calculations use binary64 unless another type is chosen (section 3). In binary64 the single-precision routines also run in 64 bits but keep their original single-precision tolerances, so prefer the double-precision version (names that begin with D) when it exists.
- Pure Python is slower than compiled code. Dense systems of about 100 unknowns are immediate; systems with thousands of unknowns are not practical.
- A calculation that takes too long can be ended with **Stop**.
- The local server has no password. Use `--host 0.0.0.0` only on a trusted private network.
- Results must be checked before they are used in engineering decisions.

## 9. Licence
MIT for the program and the SLATEC part; Boost Software License 1.0 for the part converted from Boost.Math; GNU General Public License, version 3 or later, for the part converted from GSL; BSD licence for mpmath, which calculates the elementary functions of the types other than binary64. Every user may run all routines. See the [README](../README.md#licence).
