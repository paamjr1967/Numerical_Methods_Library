from .._rt import _aint, _pow, exp, log, sin, sqrt
from .d1mach import d1mach
from .d9chu import d9chu
from .dexprl import dexprl
from .dgamma import dgamma
from .dgamr import dgamr
from .dpoch import dpoch
from .dpoch1 import dpoch1
from .xermsg import xermsg

EPS_ = [0.0]
PI = 3.141592653589793

def dchu(_A, _B, _X):
    """Compute the logarithmic confluent hypergeometric function."""
    DCHU = 0.0
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    X = _X[0][_X[1]]
    AINTB = ALNX = A0 = BEPS = B0 = C0 = FACTOR = GAMRI1 = GAMRNI = PCH1AI = PCH1I = POCHAI = 0.0
    SUM = T = XEPS1 = XI = XI1 = XN = XTOEPS = 0.0
    N = M = I = ISTRT = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if EPS_[0] == 0.0:
                EPS_[0] = d1mach(([3], 0))
            if X == 0.0:
                xermsg((['SLATEC'], 0), (['DCHU'], 0), (['X IS ZERO SO DCHU IS INFINITE'], 0), ([1], 0), ([2], 0))
            if X < 0.0:
                xermsg((['SLATEC'], 0), (['DCHU'], 0), (['X IS NEGATIVE, USE CCHU'], 0), ([2], 0), ([2], 0))
            if max(abs(A), 1.0)*max(abs(1.0 + A - B), 1.0) < 0.99*abs(X):
                DCHU = _pow(X, -A)*d9chu(_A, _B, _X)
                return DCHU
            if abs(1.0 + A - B) < sqrt(EPS_[0]):
                xermsg((['SLATEC'], 0), (['DCHU'], 0), (['ALGORITHMIS BAD WHEN 1+A-B IS NEAR ZERO FOR SMALL X'], 0), ([10], 0), ([2], 0))
            if B >= 0.0:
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
                SUM = dpoch(([1.0 + A - B], 0), ([-A], 0))*SUM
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
                SUM = dgamma(([B - 1.0], 0))*dgamr(_A)*_pow(X, 1 - N)*XTOEPS*SUM
            _p1 = 70
        if _p1 == 70:
            ISTRT = 0
            if N < 1:
                ISTRT = 1 - N
            XI = float(ISTRT)
            FACTOR = _pow(-1.0, N)*dgamr(([1.0 + A - B], 0))*_pow(X, ISTRT)
            if BEPS != 0.0:
                FACTOR = FACTOR*BEPS*PI/sin(BEPS*PI)
            POCHAI = dpoch(_A, ([XI], 0))
            GAMRI1 = dgamr(([XI + 1.0], 0))
            GAMRNI = dgamr(([AINTB + XI], 0))
            B0 = FACTOR*dpoch(_A, ([XI - BEPS], 0))*GAMRNI*dgamr(([XI + 1.0 - BEPS], 0))
            if not abs(XTOEPS - 1.0) > 0.5:
                PCH1AI = dpoch1(([A + XI], 0), ([-BEPS], 0))
                PCH1I = dpoch1(([XI + 1.0 - BEPS], 0), ([BEPS], 0))
                C0 = FACTOR*POCHAI*GAMRNI*GAMRI1*(-dpoch1(([B + XI], 0), ([-BEPS], 0)) + PCH1AI - PCH1I + BEPS*PCH1AI*PCH1I)
                XEPS1 = ALNX*dexprl(([-(BEPS*ALNX)], 0))
                DCHU = SUM + C0 + XEPS1*B0
                XN = float(N)
                for I in range(1, 1001):
                    XI = float(ISTRT + I)
                    XI1 = float(ISTRT + I - 1)
                    B0 = (A + XI1 - BEPS)*B0*X/((XN + XI1)*(XI - BEPS))
                    C0 = (A + XI1)*C0*X/((B + XI1)*XI) - ((A - 1.0)*(XN + 2.0*XI - 1.0) + XI*(XI - BEPS))*B0/(XI*(B + XI1)*(A + XI1 - BEPS))
                    T = C0 + XEPS1*B0
                    DCHU = DCHU + T
                    if abs(T) < EPS_[0]*abs(DCHU):
                        return DCHU
                xermsg((['SLATEC'], 0), (['DCHU'], 0), (['NO CONVERGENCE IN 1000 TERMS OF THE ASCENDING SERIES'], 0), ([3], 0), ([2], 0))
            A0 = FACTOR*POCHAI*dgamr(([B + XI], 0))*GAMRI1/BEPS
            B0 = XTOEPS*B0/BEPS
            DCHU = SUM + A0 - B0
            for I in range(1, 1001):
                XI = float(ISTRT + I)
                XI1 = float(ISTRT + I - 1)
                A0 = (A + XI1)*A0*X/((B + XI1)*XI)
                B0 = (A + XI1 - BEPS)*B0*X/((AINTB + XI1)*(XI - BEPS))
                T = A0 - B0
                DCHU = DCHU + T
                if abs(T) < EPS_[0]*abs(DCHU):
                    return DCHU
            xermsg((['SLATEC'], 0), (['DCHU'], 0), (['NO CONVERGENCE IN 1000 TERMS OF THE ASCENDING SERIES'], 0), ([3], 0), ([2], 0))
            DCHU = _pow(X, -A)*d9chu(_A, _B, _X)
            return DCHU
        break
    return DCHU
