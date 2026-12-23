from .._rt import _fmod, _pow, _sign, sqrt
from .d1mach import d1mach
from .xermsg import xermsg

EPS = 0.01
ONE = 1.0
THREE = 3.0
TWO = 2.0
ZERO = 0.0

def drc3jj(_L2, _L3, _M2, _M3, _L1MIN, _L1MAX, _THRCOF, _NDIM, _IER):
    """Evaluate the 3j symbol f(L1) = (  L1   L2 L3) (-M2-M3 M2 M3) for all allowed values of L1, the other parameters being held fixed."""
    L2 = _L2[0][_L2[1]]
    L3 = _L3[0][_L3[1]]
    M2 = _M2[0][_M2[1]]
    M3 = _M3[0][_M3[1]]
    L1MIN_, oL1MIN = _L1MIN
    L1MAX_, oL1MAX = _L1MAX
    NDIM = _NDIM[0][_NDIM[1]]
    IER_, oIER = _IER
    I = INDEX = LSTEP = N = NFIN = NFINP1 = NFINP2 = NFINP3 = NLIM = NSTEP2 = 0
    A1 = A1S = A2 = A2S = C1 = C1OLD = C2 = CNORM = DENOM = DV = HUGE = L1 = 0.0
    M1 = NEWFAC = OLDFAC = RATIO = SIGN1 = SIGN2 = SRHUGE = SRTINY = SUM1 = SUM2 = SUMBAC = SUMFOR = 0.0
    SUMUNI = THRESH = TINY = X = X1 = X2 = X3 = Y = Y1 = Y2 = Y3 = 0.0
    THRCOF_, oTHRCOF_ = _THRCOF
    oTHRCOF = oTHRCOF_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IER_[oIER] = 0
            HUGE = sqrt(d1mach(([2], 0))/20.0)
            SRHUGE = sqrt(HUGE)
            TINY = 1.0/HUGE
            SRTINY = 1.0/SRHUGE
            M1 = -M2 - M3
            if L2 - abs(M2) + EPS < ZERO or L3 - abs(M3) + EPS < ZERO:
                IER_[oIER] = 1
                xermsg((['SLATEC'], 0), (['DRC3JJ'], 0), (['L2-ABS(M2) or L3-ABS(M3) ' + 'less than zero.'], 0), _IER, ([1], 0))
                return
            elif _fmod(L2 + abs(M2) + EPS, ONE) >= EPS + EPS or _fmod(L3 + abs(M3) + EPS, ONE) >= EPS + EPS:
                IER_[oIER] = 2
                xermsg((['SLATEC'], 0), (['DRC3JJ'], 0), (['L2+ABS(M2) or L3+ABS(M3) ' + 'not integer.'], 0), _IER, ([1], 0))
                return
            L1MIN_[oL1MIN] = max(abs(L2 - L3), abs(M1))
            L1MAX_[oL1MAX] = L2 + L3
            if _fmod(L1MAX_[oL1MAX] - L1MIN_[oL1MIN] + EPS, ONE) >= EPS + EPS:
                IER_[oIER] = 3
                xermsg((['SLATEC'], 0), (['DRC3JJ'], 0), (['L1MAX-L1MIN not integer.'], 0), _IER, ([1], 0))
                return
            if not L1MIN_[oL1MIN] < L1MAX_[oL1MAX] - EPS:
                if L1MIN_[oL1MIN] < L1MAX_[oL1MAX] + EPS:
                    THRCOF_[oTHRCOF+1] = _pow(-ONE, int(abs(L2 + M2 - L3 + M3) + EPS))/sqrt(L1MIN_[oL1MIN] + L2 + L3 + ONE)
                    return
                IER_[oIER] = 4
                xermsg((['SLATEC'], 0), (['DRC3JJ'], 0), (['L1MIN greater than L1MAX.'], 0), _IER, ([1], 0))
                return
            NFIN = int(L1MAX_[oL1MAX] - L1MIN_[oL1MIN] + ONE + EPS)
            _t2 = NDIM - NFIN
            if _t2 < 0:
                _p1 = 21
                continue
            _p1 = 23
            continue
        if _p1 == 21:
            IER_[oIER] = 5
            xermsg((['SLATEC'], 0), (['DRC3JJ'], 0), (['Dimension of result array for ' + '3j coefficients too small.'], 0), _IER, ([1], 0))
            return
        if _p1 == 23:
            L1 = L1MIN_[oL1MIN]
            NEWFAC = 0.0
            C1 = 0.0
            THRCOF_[oTHRCOF+1] = SRTINY
            SUM1 = (L1 + L1 + ONE)*TINY
            LSTEP = 1
            while True:
                LSTEP = LSTEP + 1
                L1 = L1 + ONE
                OLDFAC = NEWFAC
                A1 = (L1 + L2 + L3 + ONE)*(L1 - L2 + L3)*(L1 + L2 - L3)*(-L1 + L2 + L3 + ONE)
                A2 = (L1 + M1)*(L1 - M1)
                NEWFAC = sqrt(A1*A2)
                if not L1 < ONE + EPS:
                    _p3 = 0
                    while True:
                        if _p3 == 0:
                            DV = -(L2*(L2 + ONE)*M1) + L3*(L3 + ONE)*M1 + L1*(L1 - ONE)*(M3 - M2)
                            DENOM = (L1 - ONE)*NEWFAC
                            _t4 = LSTEP - 2
                            if _t4 <= 0:
                                _p3 = 32
                                continue
                            _p3 = 31
                            continue
                        if _p3 == 31:
                            C1OLD = abs(C1)
                            _p3 = 32
                        if _p3 == 32:
                            C1 = -((L1 + L1 - ONE)*DV/DENOM)
                        break
                else:
                    C1 = -((L1 + L1 - ONE)*L1*(M3 - M2)/NEWFAC)
                if not LSTEP > 2:
                    X = SRTINY*C1
                    THRCOF_[oTHRCOF+2] = X
                    SUM1 = SUM1 + TINY*(L1 + L1 + ONE)*C1*C1
                    if LSTEP == NFIN:
                        _p1 = 220
                        _j = 220
                        break
                    continue
                C2 = -(L1*OLDFAC/DENOM)
                X = C1*THRCOF_[oTHRCOF+LSTEP-1] + C2*THRCOF_[oTHRCOF+LSTEP-2]
                THRCOF_[oTHRCOF+LSTEP] = X
                SUMFOR = SUM1
                SUM1 = SUM1 + (L1 + L1 + ONE)*X*X
                if LSTEP != NFIN:
                    if not abs(X) < SRHUGE:
                        for I in range(1, LSTEP + 1):
                            if abs(THRCOF_[oTHRCOF+I]) < SRTINY:
                                THRCOF_[oTHRCOF+I] = ZERO
                            THRCOF_[oTHRCOF+I] = THRCOF_[oTHRCOF+I]/SRHUGE
                        SUM1 = SUM1/HUGE
                        SUMFOR = SUMFOR/HUGE
                        X = X/SRHUGE
                    _t5 = C1OLD - abs(C1)
                    if _t5 <= 0:
                        _p1 = 100
                        _j = 100
                        break
                    continue
                break
            if _j:
                _j = 0; continue
            _p1 = 100
        if _p1 == 100:
            X1 = X
            X2 = THRCOF_[oTHRCOF+LSTEP-1]
            X3 = THRCOF_[oTHRCOF+LSTEP-2]
            NSTEP2 = NFIN - LSTEP + 3
            NFINP1 = NFIN + 1
            NFINP2 = NFIN + 2
            NFINP3 = NFIN + 3
            L1 = L1MAX_[oL1MAX]
            THRCOF_[oTHRCOF+NFIN] = SRTINY
            SUM2 = TINY*(L1 + L1 + ONE)
            L1 = L1 + TWO
            LSTEP = 1
            while True:
                LSTEP = LSTEP + 1
                L1 = L1 - ONE
                OLDFAC = NEWFAC
                A1S = (L1 + L2 + L3)*(L1 - L2 + L3 - ONE)*(L1 + L2 - L3 - ONE)*(-L1 + L2 + L3 + TWO)
                A2S = (L1 + M1 - ONE)*(L1 - M1 - ONE)
                NEWFAC = sqrt(A1S*A2S)
                DV = -(L2*(L2 + ONE)*M1) + L3*(L3 + ONE)*M1 + L1*(L1 - ONE)*(M3 - M2)
                DENOM = L1*NEWFAC
                C1 = -((L1 + L1 - ONE)*DV/DENOM)
                if not LSTEP > 2:
                    Y = SRTINY*C1
                    THRCOF_[oTHRCOF+NFIN-1] = Y
                    SUMBAC = SUM2
                    SUM2 = SUM2 + TINY*(L1 + L1 - THREE)*C1*C1
                    continue
                C2 = -((L1 - ONE)*OLDFAC/DENOM)
                Y = C1*THRCOF_[oTHRCOF+NFINP2 - LSTEP] + C2*THRCOF_[oTHRCOF+NFINP3 - LSTEP]
                if LSTEP != NSTEP2:
                    THRCOF_[oTHRCOF+NFINP1 - LSTEP] = Y
                    SUMBAC = SUM2
                    SUM2 = SUM2 + (L1 + L1 - THREE)*Y*Y
                    if abs(Y) < SRHUGE:
                        continue
                    for I in range(1, LSTEP + 1):
                        INDEX = NFIN - I + 1
                        if abs(THRCOF_[oTHRCOF+INDEX]) < SRTINY:
                            THRCOF_[oTHRCOF+INDEX] = ZERO
                        THRCOF_[oTHRCOF+INDEX] = THRCOF_[oTHRCOF+INDEX]/SRHUGE
                    SUM2 = SUM2/HUGE
                    SUMBAC = SUMBAC/HUGE
                    continue
                break
            Y3 = Y
            Y2 = THRCOF_[oTHRCOF+NFINP2 - LSTEP]
            Y1 = THRCOF_[oTHRCOF+NFINP3 - LSTEP]
            RATIO = (X1*Y1 + X2*Y2 + X3*Y3)/(X1*X1 + X2*X2 + X3*X3)
            NLIM = NFIN - NSTEP2 + 1
            if not abs(RATIO) < ONE:
                for N in range(1, NLIM + 1):
                    THRCOF_[oTHRCOF+N] = RATIO*THRCOF_[oTHRCOF+N]
                SUMUNI = RATIO*RATIO*SUMFOR + SUMBAC
                _p1 = 230
                continue
            NLIM = NLIM + 1
            RATIO = ONE/RATIO
            for N in range(NLIM, NFIN + 1):
                THRCOF_[oTHRCOF+N] = RATIO*THRCOF_[oTHRCOF+N]
            SUMUNI = SUMFOR + RATIO*RATIO*SUMBAC
            _p1 = 230
            continue
        if _p1 == 220:
            SUMUNI = SUM1
            _p1 = 230
        if _p1 == 230:
            CNORM = ONE/sqrt(SUMUNI)
            SIGN1 = _sign(ONE, THRCOF_[oTHRCOF+NFIN])
            SIGN2 = _pow(-ONE, int(abs(L2 + M2 - L3 + M3) + EPS))
            _t6 = SIGN1*SIGN2
            if _t6 <= 0:
                _p1 = 235
                continue
            _p1 = 236
            continue
        if _p1 == 235:
            CNORM = -CNORM
            _p1 = 236
        if _p1 == 236:
            if abs(CNORM) < ONE:
                THRESH = TINY/abs(CNORM)
                for N in range(1, NFIN + 1):
                    if abs(THRCOF_[oTHRCOF+N]) < THRESH:
                        THRCOF_[oTHRCOF+N] = ZERO
                    THRCOF_[oTHRCOF+N] = CNORM*THRCOF_[oTHRCOF+N]
                return
            for N in range(1, NFIN + 1):
                THRCOF_[oTHRCOF+N] = CNORM*THRCOF_[oTHRCOF+N]
            return
        break
