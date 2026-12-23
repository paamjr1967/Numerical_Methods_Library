from .._rt import exp, log
from .d9lgmc import d9lgmc
from .dgamlm import dgamlm
from .xermsg import xermsg

SQ2PIL = 0.9189385332046728
NMAX_ = [0]
FACN = [1.0, 1.0, 2.0, 6.0, 24.0, 120.0, 720.0, 5040.0, 40320.0, 362880.0, 3628800.0, 39916800.0, 479001600.0, 
    6227020800.0, 87178291200.0, 1307674368000.0, 20922789888000.0, 355687428096000.0, 6402373705728000.0, 
    1.21645100408832e+17, 2.43290200817664e+18, 5.109094217170944e+19, 1.1240007277776077e+21, 
    2.585201673888498e+22, 6.204484017332394e+23, 1.5511210043330986e+25, 4.0329146112660565e+26, 
    1.0888869450418352e+28, 3.0488834461171387e+29, 8.841761993739702e+30, 2.6525285981219107e+32]

def dfac(_N):
    """Compute the factorial function."""
    DFAC = 0.0
    N = _N[0][_N[1]]
    XMAX_ = [0.0]
    XMIN_ = [0.0]
    X = 0.0
    if NMAX_[0] == 0:
        dgamlm((XMIN_, 0), (XMAX_, 0))
        NMAX_[0] = int(XMAX_[0] - 1.0)
    if N < 0:
        xermsg((['SLATEC'], 0), (['DFAC'], 0), (['FACTORIAL OF NEGATIVE INTEGER UNDEFINED'], 0), ([1], 0), ([2], 0))
    if N <= 30:
        DFAC = FACN[N]
    if N <= 30:
        return DFAC
    if N > NMAX_[0]:
        xermsg((['SLATEC'], 0), (['DFAC'], 0), (['N SO BIG FACTORIAL(N) OVERFLOWS'], 0), ([2], 0), ([2], 0))
    X = float(N + 1)
    DFAC = exp((X - 0.5)*log(X) - X + SQ2PIL + d9lgmc(([X], 0)))
    return DFAC
