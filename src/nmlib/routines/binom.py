from .._rt import _aint, exp, log
from .alnrel import alnrel
from .r1mach import r1mach
from .r9lgmc import r9lgmc
from .xermsg import xermsg

FIRST_ = [True]
SQ2PIL = 0.9189385332046728
BILNMX_ = [0.0]
FINTMX_ = [0.0]

def binom(_N, _M):
    """Compute the binomial coefficients."""
    BINOM = 0.0
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    K = I = 0
    XN = XK = XNK = CORR = 0.0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                BILNMX_[0] = log(r1mach(([2], 0)))
                FINTMX_[0] = 0.9/r1mach(([3], 0))
            FIRST_[0] = False
            if N < 0 or M < 0:
                xermsg((['SLATEC'], 0), (['BINOM'], 0), (['N OR M LT ZERO'], 0), ([1], 0), ([2], 0))
            if N < M:
                xermsg((['SLATEC'], 0), (['BINOM'], 0), (['N LT M'], 0), ([2], 0), ([2], 0))
            K = min(M, N - M)
            if not K > 20:
                if K*log(float(max(N, 1))) > BILNMX_[0]:
                    _p1 = 30
                    continue
                BINOM = 1.0
                if K == 0:
                    return BINOM
                for I in range(1, K + 1):
                    BINOM = BINOM*float(N - I + 1)/I
                if BINOM < FINTMX_[0]:
                    BINOM = _aint(BINOM + 0.5)
                return BINOM
            _p1 = 30
        if _p1 == 30:
            if K < 9:
                xermsg((['SLATEC'], 0), (['BINOM'], 0), (['RESULT OVERFLOWS BECAUSE N AND/OR M TOO BIG'], 0), ([3], 0), ([2], 0))
            XN = float(N + 1)
            XK = float(K + 1)
            XNK = float(N - K + 1)
            CORR = r9lgmc(([XN], 0)) - r9lgmc(([XK], 0)) - r9lgmc(([XNK], 0))
            BINOM = XK*log(XNK/XK) - XN*alnrel(([-((XK - 1.0)/XN)], 0)) - 0.5*log(XN*XNK/XK) + 1.0 - SQ2PIL + CORR
            if BINOM > BILNMX_[0]:
                xermsg((['SLATEC'], 0), (['BINOM'], 0), (['RESULT OVERFLOWS BECAUSE N AND/OR M TOO BIG'], 0), ([3], 0), ([2], 0))
            BINOM = exp(BINOM)
            if BINOM < FINTMX_[0]:
                BINOM = _aint(BINOM + 0.5)
            return BINOM
        break
    return BINOM
