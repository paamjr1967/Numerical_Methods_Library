from .._rt import _aint, _pow, clog, exp, log, sqrt
from .ccot import ccot
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
PI = 3.141592653589793
NTERM_ = [0]
BOUND_ = [0.0]
DXREL_ = [0.0]
RMIN_ = [0.0]
RBIG_ = [0.0]
BERN = [0.08333333333333333, -0.008333333333333333, 0.003968253968253968, -0.004166666666666667, 
    0.007575757575757576, -0.021092796092796094, 0.08333333333333333, -0.4432598039215686, 
    3.0539543302701198, -26.456212121212122, 281.46014492753625, -3454.8853937728936, 54827.583333333336]

def cpsi(_ZIN):
    """Compute the Psi (or Digamma) function."""
    CPSI = complex(0.0, 0.0)
    ZIN = _ZIN[0][_ZIN[1]]
    Z = Z2INV = CORR = complex(0.0, 0.0)
    X = Y = CABSZ = 0.0
    N = I = NDX = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                NTERM_[0] = int(-(0.3*log(r1mach(([3], 0)))))
                BOUND_[0] = 0.1171*NTERM_[0]*_pow(0.1*r1mach(([3], 0)), -(1.0/(2*NTERM_[0] - 1)))
                DXREL_[0] = sqrt(r1mach(([4], 0)))
                RMIN_[0] = exp(max(log(r1mach(([1], 0))), -log(r1mach(([2], 0)))) + 0.011)
                RBIG_[0] = 1.0/r1mach(([3], 0))
            FIRST_[0] = False
            Z = ZIN
            X = Z.real
            Y = Z.imag
            if Y < 0.0:
                Z = Z.conjugate()
            CORR = complex(0.0, 0.0)
            CABSZ = abs(Z)
            if not (X >= 0.0 and CABSZ > BOUND_[0]):
                if X < 0.0 and abs(Y) > BOUND_[0]:
                    _p1 = 50
                    continue
                if not CABSZ < BOUND_[0]:
                    CORR = -(PI*ccot(([PI*Z], 0)))
                    Z = 1.0 - Z
                    _p1 = 50
                    continue
                if CABSZ < RMIN_[0]:
                    xermsg((['SLATEC'], 0), (['CPSI'], 0), (['CPSI CALLED WITH Z SO NEAR 0 THAT CPSI OVERFLOWS'], 0), ([2], 0), ([2], 0))
                if not (X >= -0.5 or abs(Y) > DXREL_[0]):
                    if abs((Z - _aint(X - 0.5))/X) < DXREL_[0]:
                        xermsg((['SLATEC'], 0), (['CPSI'], 0), (['ANSWER LT HALF PRECISION BECAUSE Z TOO NEAR NEGATIVE INTEGER'], 0), ([1], 0), ([1], 0))
                    if Y == 0.0 and X == _aint(X):
                        xermsg((['SLATEC'], 0), (['CPSI'], 0), (['Z IS A NEGATIVE INTEGER'], 0), ([3], 0), ([2], 0))
                N = int(sqrt(BOUND_[0]*BOUND_[0] - Y*Y) - X + 1.0)
                for I in range(1, N + 1):
                    CORR = CORR - 1.0/Z
                    Z = Z + 1.0
            _p1 = 50
        if _p1 == 50:
            if CABSZ > RBIG_[0]:
                CPSI = clog(Z) + CORR
            if not CABSZ > RBIG_[0]:
                CPSI = complex(0.0, 0.0)
                Z2INV = 1.0/(Z*Z)
                for I in range(1, NTERM_[0] + 1):
                    NDX = NTERM_[0] + 1 - I
                    CPSI = BERN[NDX-1] + Z2INV*CPSI
                CPSI = clog(Z) - 0.5/Z - CPSI*Z2INV + CORR
            if Y < 0.0:
                CPSI = CPSI.conjugate()
            return CPSI
        break
    return CPSI
