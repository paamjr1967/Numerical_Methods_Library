from .._rt import log, sin, sqrt
from .d1mach import d1mach
from .dcot import dcot
from .dexprl import dexprl
from .dpoch import dpoch
from .dpsi import dpsi
from .xermsg import xermsg

ALNEPS_ = [0.0]
PI = 3.141592653589793
SQTBIG_ = [0.0]
FIRST_ = [True]
BERN = [0.08333333333333333, -0.001388888888888889, 3.306878306878307e-05, -8.267195767195768e-07, 
    2.08767569878681e-08, -5.284190138687493e-10, 1.3382536530684679e-11, -3.3896802963225827e-13, 
    8.586062056277845e-15, -2.174868698558062e-16, 5.5090028283602295e-18, -1.3954464685812522e-19, 
    3.534707039629467e-21, -8.953517427037546e-23, 2.267952452337683e-24, -5.744724395202645e-25, 
    1.455172475614865e-27, -3.6859949406653103e-29, 9.336734257095045e-31, -2.36502241570063e-32]

def dpoch1(_A, _X):
    """Calculate a generalization of Pochhammer's symbol starting from first order."""
    DPOCH1 = 0.0
    A = _A[0][_A[1]]
    X = _X[0][_X[1]]
    ABSA = ABSX = ALNVAR = B = BINV = BP = GBK = POLY1 = Q = RHO = SINPXX = SINPX2 = 0.0
    TERM = TRIG = VAR = VAR2 = 0.0
    INCR = NTERMS = K = J = NDX = II = I = 0
    GBERN = [0.0]*21
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                SQTBIG_[0] = 1.0/sqrt(24.0*d1mach(([1], 0)))
                ALNEPS_[0] = log(d1mach(([3], 0)))
            FIRST_[0] = False
            if X == 0.0:
                DPOCH1 = dpsi(_A)
            if X == 0.0:
                return DPOCH1
            ABSX = abs(X)
            ABSA = abs(A)
            if ABSX > 0.1*ABSA:
                DPOCH1 = (dpoch(_A, _X) - 1.0)/X
                return DPOCH1
            if ABSX*log(max(ABSA, 2.0)) > 0.1:
                DPOCH1 = (dpoch(_A, _X) - 1.0)/X
                return DPOCH1
            BP = A
            if A < -0.5:
                BP = 1.0 - A - X
            INCR = 0
            if BP < 10.0:
                INCR = int(11.0 - BP)
            B = BP + INCR
            VAR = B + 0.5*(X - 1.0)
            ALNVAR = log(VAR)
            Q = X*ALNVAR
            POLY1 = 0.0
            if not VAR >= SQTBIG_[0]:
                VAR2 = (1.0/VAR)**2
                RHO = 0.5*(X + 1.0)
                GBERN[0] = 1.0
                GBERN[1] = -(RHO/12.0)
                TERM = VAR2
                POLY1 = GBERN[1]*TERM
                NTERMS = int(-(0.5*ALNEPS_[0]/ALNVAR) + 1.0)
                if NTERMS > 20:
                    xermsg((['SLATEC'], 0), (['DPOCH1'], 0), (['NTERMS IS TOO BIG, MAYBE D1MACH(3) IS BAD'], 0), ([1], 0), ([2], 0))
                if NTERMS < 2:
                    _p1 = 40
                    continue
                for K in range(2, NTERMS + 1):
                    GBK = 0.0
                    for J in range(1, K + 1):
                        NDX = K - J + 1
                        GBK = GBK + BERN[NDX-1]*GBERN[J-1]
                    GBERN[K] = -(RHO*GBK/K)
                    TERM = TERM*(2*K - 2 - X)*(2*K - 1 - X)*VAR2
                    POLY1 = POLY1 + GBERN[K]*TERM
            _p1 = 40
        if _p1 == 40:
            POLY1 = (X - 1.0)*POLY1
            DPOCH1 = dexprl(([Q], 0))*(ALNVAR + Q*POLY1) + POLY1
            if INCR != 0:
                for II in range(1, INCR + 1):
                    I = INCR - II
                    BINV = 1.0/(BP + I)
                    DPOCH1 = (DPOCH1 - BINV)/(1.0 + X*BINV)
            if BP == A:
                return DPOCH1
            SINPXX = sin(PI*X)/X
            SINPX2 = sin(0.5*PI*X)
            TRIG = SINPXX*dcot(([PI*B], 0)) - 2.0*SINPX2*(SINPX2/X)
            DPOCH1 = TRIG + (1.0 + X*TRIG)*DPOCH1
            return DPOCH1
        break
    return DPOCH1
