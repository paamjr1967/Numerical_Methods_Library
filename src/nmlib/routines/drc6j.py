from .._rt import _fmod, _pow, _sign, sqrt
from .d1mach import d1mach
from .xermsg import xermsg

EPS = 0.01
ONE = 1.0
THREE = 3.0
TWO = 2.0
ZERO = 0.0

def drc6j(_L2, _L3, _L4, _L5, _L6, _L1MIN, _L1MAX, _SIXCOF, _NDIM, _IER):
    """Evaluate the 6j symbol h(L1) = {L1 L2 L3} {L4 L5 L6} for all allowed values of L1, the other parameters being held fixed."""
    L2 = _L2[0][_L2[1]]
    L3 = _L3[0][_L3[1]]
    L4 = _L4[0][_L4[1]]
    L5 = _L5[0][_L5[1]]
    L6 = _L6[0][_L6[1]]
    L1MIN_, oL1MIN = _L1MIN
    L1MAX_, oL1MAX = _L1MAX
    NDIM = _NDIM[0][_NDIM[1]]
    IER_, oIER = _IER
    I = INDEX = LSTEP = N = NFIN = NFINP1 = NFINP2 = NFINP3 = NLIM = NSTEP2 = 0
    A1 = A1S = A2 = A2S = C1 = C1OLD = C2 = CNORM = DENOM = DV = HUGE = L1 = 0.0
    NEWFAC = OLDFAC = RATIO = SIGN1 = SIGN2 = SRHUGE = SRTINY = SUM1 = SUM2 = SUMBAC = SUMFOR = SUMUNI = 0.0
    THRESH = TINY = X = X1 = X2 = X3 = Y = Y1 = Y2 = Y3 = 0.0
    SIXCOF_, oSIXCOF_ = _SIXCOF
    oSIXCOF = oSIXCOF_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IER_[oIER] = 0
            HUGE = sqrt(d1mach(([2], 0))/20.0)
            SRHUGE = sqrt(HUGE)
            TINY = 1.0/HUGE
            SRTINY = 1.0/SRHUGE
            if _fmod(L2 + L3 + L5 + L6 + EPS, ONE) >= EPS + EPS or _fmod(L4 + L2 + L6 + EPS, ONE) >= EPS + EPS:
                IER_[oIER] = 1
                xermsg((['SLATEC'], 0), (['DRC6J'], 0), (['L2+L3+L5+L6 or L4+L2+L6 not ' + 'integer.'], 0), _IER, ([1], 0))
                return
            elif L4 + L2 - L6 < ZERO or L4 - L2 + L6 < ZERO or -L4 + L2 + L6 < ZERO:
                IER_[oIER] = 2
                xermsg((['SLATEC'], 0), (['DRC6J'], 0), (['L4, L2, L6 triangular ' + 'condition not satisfied.'], 0), _IER, ([1], 0))
                return
            elif L4 - L5 + L3 < ZERO or L4 + L5 - L3 < ZERO or -L4 + L5 + L3 < ZERO:
                IER_[oIER] = 3
                xermsg((['SLATEC'], 0), (['DRC6J'], 0), (['L4, L5, L3 triangular ' + 'condition not satisfied.'], 0), _IER, ([1], 0))
                return
            L1MIN_[oL1MIN] = max(abs(L2 - L3), abs(L5 - L6))
            L1MAX_[oL1MAX] = min(L2 + L3, L5 + L6)
            if _fmod(L1MAX_[oL1MAX] - L1MIN_[oL1MIN] + EPS, ONE) >= EPS + EPS:
                IER_[oIER] = 4
                xermsg((['SLATEC'], 0), (['DRC6J'], 0), (['L1MAX-L1MIN not integer.'], 0), _IER, ([1], 0))
                return
            if not L1MIN_[oL1MIN] < L1MAX_[oL1MAX] - EPS:
                if L1MIN_[oL1MIN] < L1MAX_[oL1MAX] + EPS:
                    SIXCOF_[oSIXCOF+1] = _pow(-ONE, int(L2 + L3 + L5 + L6 + EPS))/sqrt((L1MIN_[oL1MIN] + L1MIN_[oL1MIN] + ONE)*(L4 + L4 + ONE))
                    return
                IER_[oIER] = 5
                xermsg((['SLATEC'], 0), (['DRC6J'], 0), (['L1MIN greater than L1MAX.'], 0), _IER, ([1], 0))
                return
            NFIN = int(L1MAX_[oL1MAX] - L1MIN_[oL1MIN] + ONE + EPS)
            _t2 = NDIM - NFIN
            if _t2 < 0:
                _p1 = 21
                continue
            _p1 = 23
            continue
        if _p1 == 21:
            IER_[oIER] = 6
            xermsg((['SLATEC'], 0), (['DRC6J'], 0), (['Dimension of result array for 6j ' + 'coefficients too small.'], 0), _IER, ([1], 0))
            return
        if _p1 == 23:
            L1 = L1MIN_[oL1MIN]
            NEWFAC = 0.0
            C1 = 0.0
            SIXCOF_[oSIXCOF+1] = SRTINY
            SUM1 = (L1 + L1 + ONE)*TINY
            LSTEP = 1
            while True:
                LSTEP = LSTEP + 1
                L1 = L1 + ONE
                OLDFAC = NEWFAC
                A1 = (L1 + L2 + L3 + ONE)*(L1 - L2 + L3)*(L1 + L2 - L3)*(-L1 + L2 + L3 + ONE)
                A2 = (L1 + L5 + L6 + ONE)*(L1 - L5 + L6)*(L1 + L5 - L6)*(-L1 + L5 + L6 + ONE)
                NEWFAC = sqrt(A1*A2)
                if not L1 < ONE + EPS:
                    _p3 = 0
                    while True:
                        if _p3 == 0:
                            DV = TWO*(L2*(L2 + ONE)*L5*(L5 + ONE) + L3*(L3 + ONE)*L6*(L6 + ONE) - L1*(L1 - ONE)*L4*(L4 + ONE)) - (L2*(L2 + ONE) + L3*(L3 + ONE) - L1*(L1 - ONE))*(L5*(L5 + ONE) + L6*(L6 + ONE) - L1*(L1 - ONE))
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
                    C1 = -(TWO*(L2*(L2 + ONE) + L5*(L5 + ONE) - L4*(L4 + ONE))/NEWFAC)
                if not LSTEP > 2:
                    X = SRTINY*C1
                    SIXCOF_[oSIXCOF+2] = X
                    SUM1 = SUM1 + TINY*(L1 + L1 + ONE)*C1*C1
                    if LSTEP == NFIN:
                        _p1 = 220
                        _j = 220
                        break
                    continue
                C2 = -(L1*OLDFAC/DENOM)
                X = C1*SIXCOF_[oSIXCOF+LSTEP-1] + C2*SIXCOF_[oSIXCOF+LSTEP-2]
                SIXCOF_[oSIXCOF+LSTEP] = X
                SUMFOR = SUM1
                SUM1 = SUM1 + (L1 + L1 + ONE)*X*X
                if LSTEP != NFIN:
                    if not abs(X) < SRHUGE:
                        for I in range(1, LSTEP + 1):
                            if abs(SIXCOF_[oSIXCOF+I]) < SRTINY:
                                SIXCOF_[oSIXCOF+I] = ZERO
                            SIXCOF_[oSIXCOF+I] = SIXCOF_[oSIXCOF+I]/SRHUGE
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
            X2 = SIXCOF_[oSIXCOF+LSTEP-1]
            X3 = SIXCOF_[oSIXCOF+LSTEP-2]
            NFINP1 = NFIN + 1
            NFINP2 = NFIN + 2
            NFINP3 = NFIN + 3
            NSTEP2 = NFIN - LSTEP + 3
            L1 = L1MAX_[oL1MAX]
            SIXCOF_[oSIXCOF+NFIN] = SRTINY
            SUM2 = (L1 + L1 + ONE)*TINY
            L1 = L1 + TWO
            LSTEP = 1
            while True:
                LSTEP = LSTEP + 1
                L1 = L1 - ONE
                OLDFAC = NEWFAC
                A1S = (L1 + L2 + L3)*(L1 - L2 + L3 - ONE)*(L1 + L2 - L3 - ONE)*(-L1 + L2 + L3 + TWO)
                A2S = (L1 + L5 + L6)*(L1 - L5 + L6 - ONE)*(L1 + L5 - L6 - ONE)*(-L1 + L5 + L6 + TWO)
                NEWFAC = sqrt(A1S*A2S)
                DV = TWO*(L2*(L2 + ONE)*L5*(L5 + ONE) + L3*(L3 + ONE)*L6*(L6 + ONE) - L1*(L1 - ONE)*L4*(L4 + ONE)) - (L2*(L2 + ONE) + L3*(L3 + ONE) - L1*(L1 - ONE))*(L5*(L5 + ONE) + L6*(L6 + ONE) - L1*(L1 - ONE))
                DENOM = L1*NEWFAC
                C1 = -((L1 + L1 - ONE)*DV/DENOM)
                if not LSTEP > 2:
                    Y = SRTINY*C1
                    SIXCOF_[oSIXCOF+NFIN-1] = Y
                    if LSTEP == NSTEP2:
                        _p1 = 200
                        _j = 200
                        break
                    SUMBAC = SUM2
                    SUM2 = SUM2 + (L1 + L1 - THREE)*C1*C1*TINY
                    continue
                C2 = -((L1 - ONE)*OLDFAC/DENOM)
                Y = C1*SIXCOF_[oSIXCOF+NFINP2 - LSTEP] + C2*SIXCOF_[oSIXCOF+NFINP3 - LSTEP]
                if LSTEP != NSTEP2:
                    SIXCOF_[oSIXCOF+NFINP1 - LSTEP] = Y
                    SUMBAC = SUM2
                    SUM2 = SUM2 + (L1 + L1 - THREE)*Y*Y
                    if abs(Y) < SRHUGE:
                        continue
                    for I in range(1, LSTEP + 1):
                        INDEX = NFIN - I + 1
                        if abs(SIXCOF_[oSIXCOF+INDEX]) < SRTINY:
                            SIXCOF_[oSIXCOF+INDEX] = ZERO
                        SIXCOF_[oSIXCOF+INDEX] = SIXCOF_[oSIXCOF+INDEX]/SRHUGE
                    SUMBAC = SUMBAC/HUGE
                    SUM2 = SUM2/HUGE
                    continue
                break
            if _j:
                _j = 0; continue
            _p1 = 200
        if _p1 == 200:
            Y3 = Y
            Y2 = SIXCOF_[oSIXCOF+NFINP2 - LSTEP]
            Y1 = SIXCOF_[oSIXCOF+NFINP3 - LSTEP]
            RATIO = (X1*Y1 + X2*Y2 + X3*Y3)/(X1*X1 + X2*X2 + X3*X3)
            NLIM = NFIN - NSTEP2 + 1
            if not abs(RATIO) < ONE:
                for N in range(1, NLIM + 1):
                    SIXCOF_[oSIXCOF+N] = RATIO*SIXCOF_[oSIXCOF+N]
                SUMUNI = RATIO*RATIO*SUMFOR + SUMBAC
                _p1 = 230
                continue
            NLIM = NLIM + 1
            RATIO = ONE/RATIO
            for N in range(NLIM, NFIN + 1):
                SIXCOF_[oSIXCOF+N] = RATIO*SIXCOF_[oSIXCOF+N]
            SUMUNI = SUMFOR + RATIO*RATIO*SUMBAC
            _p1 = 230
            continue
        if _p1 == 220:
            SUMUNI = SUM1
            _p1 = 230
        if _p1 == 230:
            CNORM = ONE/sqrt((L4 + L4 + ONE)*SUMUNI)
            SIGN1 = _sign(ONE, SIXCOF_[oSIXCOF+NFIN])
            SIGN2 = _pow(-ONE, int(L2 + L3 + L5 + L6 + EPS))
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
                    if abs(SIXCOF_[oSIXCOF+N]) < THRESH:
                        SIXCOF_[oSIXCOF+N] = ZERO
                    SIXCOF_[oSIXCOF+N] = CNORM*SIXCOF_[oSIXCOF+N]
                return
            for N in range(1, NFIN + 1):
                SIXCOF_[oSIXCOF+N] = CNORM*SIXCOF_[oSIXCOF+N]
            return
        break
