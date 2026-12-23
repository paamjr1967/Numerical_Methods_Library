from .._rt import _aint, _fmod, _sign, exp, log, sqrt
from .csevl import csevl
from .inits import inits
from .r1mach import r1mach
from .xermsg import xermsg

FIRST_ = [True]
PI2REC = 0.011619772367581343
NTERMS_ = [0]
XMAX_ = [0.0]
XSML_ = [0.0]
XMIN_ = [0.0]
SQEPS_ = [0.0]
COTCS = [0.2402591609829563, -0.016533031601500228, -4.2998391931724e-05, -1.59283223327e-07, -6.19109313e-10, 
    -2.430197e-12, -9.56e-15, -3.7e-17]

def cot(_X):
    """Compute the cotangent."""
    COT = 0.0
    X = _X[0][_X[1]]
    Y = AINTY = YREM = PRODBG = AINTY2 = 0.0
    IFN = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                NTERMS_[0] = inits((COTCS, 0), ([8], 0), ([0.1*r1mach(([3], 0))], 0))
                XMAX_[0] = 1.0/r1mach(([4], 0))
                XSML_[0] = sqrt(3.0*r1mach(([3], 0)))
                XMIN_[0] = exp(max(log(r1mach(([1], 0))), -log(r1mach(([2], 0)))) + 0.01)
                SQEPS_[0] = sqrt(r1mach(([4], 0)))
            FIRST_[0] = False
            Y = abs(X)
            if abs(X) < XMIN_[0]:
                xermsg((['SLATEC'], 0), (['COT'], 0), (['ABS(X) IS ZERO OR SO SMALL COT OVERFLOWS'], 0), ([2], 0), ([2], 0))
            if Y > XMAX_[0]:
                xermsg((['SLATEC'], 0), (['COT'], 0), (['NO PRECISION BECAUSE ABS(X) IS TOO BIG'], 0), ([3], 0), ([2], 0))
            AINTY = _aint(Y)
            YREM = Y - AINTY
            PRODBG = 0.625*AINTY
            AINTY = _aint(PRODBG)
            Y = PRODBG - AINTY + 0.625*YREM + Y*PI2REC
            AINTY2 = _aint(Y)
            AINTY = AINTY + AINTY2
            Y = Y - AINTY2
            IFN = int(_fmod(AINTY, 2.0))
            if IFN == 1:
                Y = 1.0 - Y
            if abs(X) > 0.5 and Y < abs(X)*SQEPS_[0]:
                xermsg((['SLATEC'], 0), (['COT'], 0), (['ANSWER LT HALF PRECISION, ABS(X) TOO BIG OR X NEAR N*PI ' + '(N.NE.0)'], 0), ([1], 0), ([1], 0))
            if not Y > 0.25:
                COT = 1.0/X
                if Y > XSML_[0]:
                    COT = (0.5 + csevl(([32.0*Y*Y - 1.0], 0), (COTCS, 0), (NTERMS_, 0)))/Y
            else:
                if not Y > 0.5:
                    COT = (0.5 + csevl(([8.0*Y*Y - 1.0], 0), (COTCS, 0), (NTERMS_, 0)))/(0.5*Y)
                    COT = (COT*COT - 1.0)*0.5/COT
                    _p1 = 40
                    continue
                COT = (0.5 + csevl(([2.0*Y*Y - 1.0], 0), (COTCS, 0), (NTERMS_, 0)))/(0.25*Y)
                COT = (COT*COT - 1.0)*0.5/COT
                COT = (COT*COT - 1.0)*0.5/COT
            _p1 = 40
        if _p1 == 40:
            if X != 0.0:
                COT = _sign(COT, X)
            if IFN == 1:
                COT = -COT
            return COT
        break
    return COT
