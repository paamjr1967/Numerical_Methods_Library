from .._rt import _aint, exp, log
from .d1mach import d1mach
from .d9lgmc import d9lgmc
from .dlnrel import dlnrel
from .xermsg import xermsg

FINTMX_ = [0.0]
SQ2PIL = 0.9189385332046728
BILNMX_ = [0.0]
FIRST_ = [True]

def dbinom(_N, _M):
    """Compute the binomial coefficients."""
    DBINOM = 0.0
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    CORR = XK = XN = XNK = 0.0
    K = I = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                BILNMX_[0] = log(d1mach(([2], 0))) - 0.0001
                FINTMX_[0] = 0.9/d1mach(([3], 0))
            FIRST_[0] = False
            if N < 0 or M < 0:
                xermsg((['SLATEC'], 0), (['DBINOM'], 0), (['N OR M LT ZERO'], 0), ([1], 0), ([2], 0))
            if N < M:
                xermsg((['SLATEC'], 0), (['DBINOM'], 0), (['N LT M'], 0), ([2], 0), ([2], 0))
            K = min(M, N - M)
            if not K > 20:
                if K*log(float(max(N, 1))) > BILNMX_[0]:
                    _p1 = 30
                    continue
                DBINOM = 1.0
                if K == 0:
                    return DBINOM
                for I in range(1, K + 1):
                    XN = float(N - I + 1)
                    XK = float(I)
                    DBINOM = DBINOM*(XN/XK)
                if DBINOM < FINTMX_[0]:
                    DBINOM = _aint(DBINOM + 0.5)
                return DBINOM
            _p1 = 30
        if _p1 == 30:
            if K < 9:
                xermsg((['SLATEC'], 0), (['DBINOM'], 0), (['RESULT OVERFLOWS BECAUSE N AND/OR M TOO BIG'], 0), ([3], 0), ([2], 0))
            XN = float(N + 1)
            XK = float(K + 1)
            XNK = float(N - K + 1)
            CORR = d9lgmc(([XN], 0)) - d9lgmc(([XK], 0)) - d9lgmc(([XNK], 0))
            DBINOM = XK*log(XNK/XK) - XN*dlnrel(([-((XK - 1.0)/XN)], 0)) - 0.5*log(XN*XNK/XK) + 1.0 - SQ2PIL + CORR
            if DBINOM > BILNMX_[0]:
                xermsg((['SLATEC'], 0), (['DBINOM'], 0), (['RESULT OVERFLOWS BECAUSE N AND/OR M TOO BIG'], 0), ([3], 0), ([2], 0))
            DBINOM = exp(DBINOM)
            if DBINOM < FINTMX_[0]:
                DBINOM = _aint(DBINOM + 0.5)
            return DBINOM
        break
    return DBINOM
