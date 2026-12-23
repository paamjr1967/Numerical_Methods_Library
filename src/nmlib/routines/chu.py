from .._rt import _aint, _pow, exp, log, sin, sqrt
from .exprel import exprel
from .gamma import gamma
from .gamr import gamr
from .poch import poch
from .poch1 import poch1
from .r1mach import r1mach
from .r9chu import r9chu
from .xermsg import xermsg

PI = 3.141592653589793
EPS_ = [0.0]

def chu(_A, _B, _X):
    """Compute the logarithmic confluent hypergeometric function."""
    CHU = 0.0
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    X = _X[0][_X[1]]
    AINTB = BEPS = ALNX = XTOEPS = SUM = T = XI1 = XI = FACTOR = POCHAI = GAMRI1 = GAMRNI = 0.0
    B0 = PCH1AI = PCH1I = C0 = XEPS1 = XN = A0 = 0.0
    N = M = I = ISTRT = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if EPS_[0] == 0.0:
                EPS_[0] = r1mach(([3], 0))
            if X == 0.0:
                xermsg((['SLATEC'], 0), (['CHU'], 0), (['X IS ZERO SO CHU IS INFINITE'], 0), ([1], 0), ([2], 0))
            if X < 0.0:
                xermsg((['SLATEC'], 0), (['CHU'], 0), (['X IS NEGATIVE, USE CCHU'], 0), ([2], 0), ([2], 0))
            if max(abs(A), 1.0)*max(abs(1.0 + A - B), 1.0) < 0.99*abs(X):
                CHU = _pow(X, -A)*r9chu(_A, _B, _X)
                return CHU
            if abs(1.0 + A - B) < sqrt(EPS_[0]):
                xermsg((['SLATEC'], 0), (['CHU'], 0), (['ALGORITHM IS BAD WHEN 1+A-B IS NEAR ZERO FOR SMALL X'], 0), ([10], 0), ([2], 0))
            AINTB = _aint(B + 0.5)
            if B < 0.0:
                AINTB = _aint(B - 0.5)
            BEPS = B - AINTB
            N = int(AINTB)
            ALNX = log(X)
            XTOEPS = exp(-(BEPS*ALNX))
            if not N >= 1:
                SUM = 1.0
                if N != 0:
                    T = 1.0
                    M = -N
                    for I in range(1, M + 1):
                        XI1 = float(I - 1)
                        T = T*(A + XI1)*X/((B + XI1)*(XI1 + 1.0))
                        SUM = SUM + T
                SUM = poch(([1.0 + A - B], 0), ([-A], 0))*SUM
            else:
                SUM = 0.0
                M = N - 2
                if M < 0:
                    _p1 = 70
                    continue
                T = 1.0
                SUM = 1.0
                if M != 0:
                    for I in range(1, M + 1):
                        XI = float(I)
                        T = T*(A - B + XI)*X/((1.0 - B + XI)*XI)
                        SUM = SUM + T
                SUM = gamma(([B - 1.0], 0))*gamr(_A)*_pow(X, 1 - N)*XTOEPS*SUM
            _p1 = 70
        if _p1 == 70:
            ISTRT = 0
            if N < 1:
                ISTRT = 1 - N
            XI = float(ISTRT)
            FACTOR = _pow(-1.0, N)*gamr(([1.0 + A - B], 0))*_pow(X, ISTRT)
            if BEPS != 0.0:
                FACTOR = FACTOR*BEPS*PI/sin(BEPS*PI)
            POCHAI = poch(_A, ([XI], 0))
            GAMRI1 = gamr(([XI + 1.0], 0))
            GAMRNI = gamr(([AINTB + XI], 0))
            B0 = FACTOR*poch(_A, ([XI - BEPS], 0))*GAMRNI*gamr(([XI + 1.0 - BEPS], 0))
            if not abs(XTOEPS - 1.0) > 0.5:
                PCH1AI = poch1(([A + XI], 0), ([-BEPS], 0))
                PCH1I = poch1(([XI + 1.0 - BEPS], 0), ([BEPS], 0))
                C0 = FACTOR*POCHAI*GAMRNI*GAMRI1*(-poch1(([B + XI], 0), ([-BEPS], 0)) + PCH1AI - PCH1I + BEPS*PCH1AI*PCH1I)
                XEPS1 = ALNX*exprel(([-(BEPS*ALNX)], 0))
                CHU = SUM + C0 + XEPS1*B0
                XN = float(N)
                for I in range(1, 1001):
                    XI = float(ISTRT + I)
                    XI1 = float(ISTRT + I - 1)
                    B0 = (A + XI1 - BEPS)*B0*X/((XN + XI1)*(XI - BEPS))
                    C0 = (A + XI1)*C0*X/((B + XI1)*XI) - ((A - 1.0)*(XN + 2.0*XI - 1.0) + XI*(XI - BEPS))*B0/(XI*(B + XI1)*(A + XI1 - BEPS))
                    T = C0 + XEPS1*B0
                    CHU = CHU + T
                    if abs(T) < EPS_[0]*abs(CHU):
                        return CHU
                xermsg((['SLATEC'], 0), (['CHU'], 0), (['NO CONVERGENCE IN 1000 TERMS OF THE ASCENDING SERIES'], 0), ([3], 0), ([2], 0))
            A0 = FACTOR*POCHAI*gamr(([B + XI], 0))*GAMRI1/BEPS
            B0 = XTOEPS*B0/BEPS
            CHU = SUM + A0 - B0
            for I in range(1, 1001):
                XI = float(ISTRT + I)
                XI1 = float(ISTRT + I - 1)
                A0 = (A + XI1)*A0*X/((B + XI1)*XI)
                B0 = (A + XI1 - BEPS)*B0*X/((AINTB + XI1)*(XI - BEPS))
                T = A0 - B0
                CHU = CHU + T
                if abs(T) < EPS_[0]*abs(CHU):
                    return CHU
            xermsg((['SLATEC'], 0), (['CHU'], 0), (['NO CONVERGENCE IN 1000 TERMS OF THE ASCENDING SERIES'], 0), ([3], 0), ([2], 0))
            CHU = _pow(X, -A)*r9chu(_A, _B, _X)
            return CHU
        break
    return CHU
