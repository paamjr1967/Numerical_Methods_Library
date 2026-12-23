from .._rt import exp, log
from .gamlim import gamlim
from .r9lgmc import r9lgmc
from .xermsg import xermsg

SQ2PIL = 0.9189385332046728
NMAX_ = [0]
FACN = [1.0, 1.0, 2.0, 6.0, 24.0, 120.0, 720.0, 5040.0, 40320.0, 362880.0, 3628800.0, 39916800.0, 479001600.0, 
    6227020800.0, 87178291200.0, 1307674368000.0, 20922789888000.0, 355687428096000.0, 6402373705728000.0, 
    1.21645100408832e+17, 2.43290200817664e+18, 5.109094217170944e+19, 1.1240007277776077e+21, 
    2.585201673888498e+22, 6.204484017332394e+23, 1.5511210043330986e+25]

def fac(_N):
    """Compute the factorial function."""
    FAC = 0.0
    N = _N[0][_N[1]]
    XMIN_ = [0.0]
    XMAX_ = [0.0]
    X = 0.0
    if NMAX_[0] == 0:
        gamlim((XMIN_, 0), (XMAX_, 0))
        NMAX_[0] = int(XMAX_[0] - 1.0)
    if N < 0:
        xermsg((['SLATEC'], 0), (['FAC'], 0), (['FACTORIAL OF NEGATIVE INTEGER UNDEFINED'], 0), ([1], 0), ([2], 0))
    if N <= 25:
        FAC = FACN[N]
    if N <= 25:
        return FAC
    if N > NMAX_[0]:
        xermsg((['SLATEC'], 0), (['FAC'], 0), (['N SO BIG FACTORIAL(N) OVERFLOWS'], 0), ([2], 0), ([2], 0))
    X = float(N + 1)
    FAC = exp((X - 0.5)*log(X) - X + SQ2PIL + r9lgmc(([X], 0)))
    return FAC
