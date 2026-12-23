from .._rt import _aint, _fmod, _sign, exp, log, sqrt
from .d1mach import d1mach
from .dcsevl import dcsevl
from .initds import initds
from .xermsg import xermsg

PI2REC = 0.011619772367581343
SQEPS_ = [0.0]
XMAX_ = [0.0]
XMIN_ = [0.0]
XSML_ = [0.0]
FIRST_ = [True]
NTERMS_ = [0]
COTCS = [0.2402591609829563, -0.016533031601500228, -4.299839193172402e-05, -1.5928322332754105e-07, 
    -6.191093135129349e-10, -2.430197415072646e-12, -9.56093675880008e-15, -3.763537981945806e-17, 
    -1.4816657464674657e-19, -5.833356589036665e-22, -2.2966264696464578e-24, -9.041970573074833e-27, 
    -3.5598855192060006e-29, -1.4015513982429867e-31, -5.518004368725333e-34]

def dcot(_X):
    """Compute the cotangent."""
    DCOT = 0.0
    X = _X[0][_X[1]]
    AINTY = AINTY2 = Y = YREM = PRODBG = 0.0
    IFN = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                NTERMS_[0] = initds((COTCS, 0), ([15], 0), ([0.1*d1mach(([3], 0))], 0))
                XMAX_[0] = 1.0/d1mach(([4], 0))
                XSML_[0] = sqrt(3.0*d1mach(([3], 0)))
                XMIN_[0] = exp(max(log(d1mach(([1], 0))), -log(d1mach(([2], 0)))) + 0.01)
                SQEPS_[0] = sqrt(d1mach(([4], 0)))
            FIRST_[0] = False
            Y = abs(X)
            if Y < XMIN_[0]:
                xermsg((['SLATEC'], 0), (['DCOT'], 0), (['ABS(X) IS ZERO OR SO SMALL DCOT OVERFLOWS'], 0), ([2], 0), ([2], 0))
            if Y > XMAX_[0]:
                xermsg((['SLATEC'], 0), (['DCOT'], 0), (['NO PRECISION BECAUSE ABS(X) IS TOO BIG'], 0), ([3], 0), ([2], 0))
            AINTY = _aint(Y)
            YREM = Y - AINTY
            PRODBG = 0.625*AINTY
            AINTY = _aint(PRODBG)
            Y = PRODBG - AINTY + 0.625*YREM + PI2REC*Y
            AINTY2 = _aint(Y)
            AINTY = AINTY + AINTY2
            Y = Y - AINTY2
            IFN = int(_fmod(AINTY, 2.0))
            if IFN == 1:
                Y = 1.0 - Y
            if abs(X) > 0.5 and Y < abs(X)*SQEPS_[0]:
                xermsg((['SLATEC'], 0), (['DCOT'], 0), (['ANSWER LT HALF PRECISION, ABS(X) TOO BIG OR X NEAR N*PI ' + '(N.NE.0)'], 0), ([1], 0), ([1], 0))
            if not Y > 0.25:
                DCOT = 1.0/X
                if Y > XSML_[0]:
                    DCOT = (0.5 + dcsevl(([32.0*Y*Y - 1.0], 0), (COTCS, 0), (NTERMS_, 0)))/Y
            else:
                if not Y > 0.5:
                    DCOT = (0.5 + dcsevl(([8.0*Y*Y - 1.0], 0), (COTCS, 0), (NTERMS_, 0)))/(0.5*Y)
                    DCOT = (DCOT*DCOT - 1.0)*0.5/DCOT
                    _p1 = 40
                    continue
                DCOT = (0.5 + dcsevl(([2.0*Y*Y - 1.0], 0), (COTCS, 0), (NTERMS_, 0)))/(0.25*Y)
                DCOT = (DCOT*DCOT - 1.0)*0.5/DCOT
                DCOT = (DCOT*DCOT - 1.0)*0.5/DCOT
            _p1 = 40
        if _p1 == 40:
            if X != 0.0:
                DCOT = _sign(DCOT, X)
            if IFN == 1:
                DCOT = -DCOT
            return DCOT
        break
    return DCOT
