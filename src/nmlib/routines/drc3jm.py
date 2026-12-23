from .._rt import _fmod, _pow, _sign, sqrt
from .d1mach import d1mach
from .xermsg import xermsg

EPS = 0.01
ONE = 1.0
TWO = 2.0
ZERO = 0.0

def drc3jm(_L1, _L2, _L3, _M1, _M2MIN, _M2MAX, _THRCOF, _NDIM, _IER):
    """Evaluate the 3j symbol g(M2) = (L1 L2   L3  ) (M1 M2 -M1-M2) for all allowed values of M2, the other parameters being held fixed."""
    L1 = _L1[0][_L1[1]]
    L2 = _L2[0][_L2[1]]
    L3 = _L3[0][_L3[1]]
    M1 = _M1[0][_M1[1]]
    M2MIN_, oM2MIN = _M2MIN
    M2MAX_, oM2MAX = _M2MAX
    NDIM = _NDIM[0][_NDIM[1]]
    IER_, oIER = _IER
    I = INDEX = LSTEP = N = NFIN = NFINP1 = NFINP2 = NFINP3 = NLIM = NSTEP2 = 0
    A1 = A1S = C1 = C1OLD = C2 = CNORM = DV = HUGE = M2 = M3 = NEWFAC = OLDFAC = 0.0
    RATIO = SIGN1 = SIGN2 = SRHUGE = SRTINY = SUM1 = SUM2 = SUMBAC = SUMFOR = SUMUNI = THRESH = TINY = 0.0
    X = X1 = X2 = X3 = Y = Y1 = Y2 = Y3 = 0.0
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
            if L1 - abs(M1) + EPS < ZERO or _fmod(L1 + abs(M1) + EPS, ONE) >= EPS + EPS:
                IER_[oIER] = 1
                xermsg((['SLATEC'], 0), (['DRC3JM'], 0), (['L1-ABS(M1) less than zero or ' + 'L1+ABS(M1) not integer.'], 0), _IER, ([1], 0))
                return
            elif L1 + L2 - L3 < -EPS or L1 - L2 + L3 < -EPS or -L1 + L2 + L3 < -EPS:
                IER_[oIER] = 2
                xermsg((['SLATEC'], 0), (['DRC3JM'], 0), (['L1, L2, L3 do not satisfy ' + 'triangular condition.'], 0), _IER, ([1], 0))
                return
            elif _fmod(L1 + L2 + L3 + EPS, ONE) >= EPS + EPS:
                IER_[oIER] = 3
                xermsg((['SLATEC'], 0), (['DRC3JM'], 0), (['L1+L2+L3 not integer.'], 0), _IER, ([1], 0))
                return
            M2MIN_[oM2MIN] = max(-L2, -L3 - M1)
            M2MAX_[oM2MAX] = min(L2, L3 - M1)
            if _fmod(M2MAX_[oM2MAX] - M2MIN_[oM2MIN] + EPS, ONE) >= EPS + EPS:
                IER_[oIER] = 4
                xermsg((['SLATEC'], 0), (['DRC3JM'], 0), (['M2MAX-M2MIN not integer.'], 0), _IER, ([1], 0))
                return
            if not M2MIN_[oM2MIN] < M2MAX_[oM2MAX] - EPS:
                if M2MIN_[oM2MIN] < M2MAX_[oM2MAX] + EPS:
                    THRCOF_[oTHRCOF+1] = _pow(-ONE, int(abs(L2 - L3 - M1) + EPS))/sqrt(L1 + L2 + L3 + ONE)
                    return
                IER_[oIER] = 5
                xermsg((['SLATEC'], 0), (['DRC3JM'], 0), (['M2MIN greater than M2MAX.'], 0), _IER, ([1], 0))
                return
            NFIN = int(M2MAX_[oM2MAX] - M2MIN_[oM2MIN] + ONE + EPS)
            _t2 = NDIM - NFIN
            if _t2 < 0:
                _p1 = 21
                continue
            _p1 = 23
            continue
        if _p1 == 21:
            IER_[oIER] = 6
            xermsg((['SLATEC'], 0), (['DRC3JM'], 0), (['Dimension of result array for ' + '3j coefficients too small.'], 0), _IER, ([1], 0))
            return
        if _p1 == 23:
            M2 = M2MIN_[oM2MIN]
            THRCOF_[oTHRCOF+1] = SRTINY
            NEWFAC = 0.0
            C1 = 0.0
            SUM1 = TINY
            LSTEP = 1
            while True:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        LSTEP = LSTEP + 1
                        M2 = M2 + ONE
                        M3 = -M1 - M2
                        OLDFAC = NEWFAC
                        A1 = (L2 - M2 + ONE)*(L2 + M2)*(L3 + M3 + ONE)*(L3 - M3)
                        NEWFAC = sqrt(A1)
                        DV = (L1 + L2 + L3 + ONE)*(L2 + L3 - L1) - (L2 - M2 + ONE)*(L3 + M3 + ONE) - (L2 + M2 - ONE)*(L3 - M3 - ONE)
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
                        C1 = -(DV/NEWFAC)
                        if not LSTEP > 2:
                            X = SRTINY*C1
                            THRCOF_[oTHRCOF+2] = X
                            SUM1 = SUM1 + TINY*C1*C1
                            if LSTEP == NFIN:
                                _p1 = 220
                                _j = 220
                                break
                            _j = 30
                            break
                        C2 = -(OLDFAC/NEWFAC)
                        X = C1*THRCOF_[oTHRCOF+LSTEP-1] + C2*THRCOF_[oTHRCOF+LSTEP-2]
                        THRCOF_[oTHRCOF+LSTEP] = X
                        SUMFOR = SUM1
                        SUM1 = SUM1 + X*X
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
                            _j = 30
                            break
                    break
                if _j in (30,):
                    _j = 0; continue
                if _j: break
                break
            if _j:
                _j = 0; continue
            _p1 = 100
        if _p1 == 100:
            NSTEP2 = NFIN - LSTEP + 3
            X1 = X
            X2 = THRCOF_[oTHRCOF+LSTEP-1]
            X3 = THRCOF_[oTHRCOF+LSTEP-2]
            NFINP1 = NFIN + 1
            NFINP2 = NFIN + 2
            NFINP3 = NFIN + 3
            THRCOF_[oTHRCOF+NFIN] = SRTINY
            SUM2 = TINY
            M2 = M2MAX_[oM2MAX] + TWO
            LSTEP = 1
            while True:
                LSTEP = LSTEP + 1
                M2 = M2 - ONE
                M3 = -M1 - M2
                OLDFAC = NEWFAC
                A1S = (L2 - M2 + TWO)*(L2 + M2 - ONE)*(L3 + M3 + TWO)*(L3 - M3 - ONE)
                NEWFAC = sqrt(A1S)
                DV = (L1 + L2 + L3 + ONE)*(L2 + L3 - L1) - (L2 - M2 + ONE)*(L3 + M3 + ONE) - (L2 + M2 - ONE)*(L3 - M3 - ONE)
                C1 = -(DV/NEWFAC)
                if not LSTEP > 2:
                    Y = SRTINY*C1
                    THRCOF_[oTHRCOF+NFIN-1] = Y
                    if LSTEP == NSTEP2:
                        _p1 = 200
                        _j = 200
                        break
                    SUMBAC = SUM2
                    SUM2 = SUM2 + Y*Y
                    continue
                C2 = -(OLDFAC/NEWFAC)
                Y = C1*THRCOF_[oTHRCOF+NFINP2 - LSTEP] + C2*THRCOF_[oTHRCOF+NFINP3 - LSTEP]
                if LSTEP != NSTEP2:
                    THRCOF_[oTHRCOF+NFINP1 - LSTEP] = Y
                    SUMBAC = SUM2
                    SUM2 = SUM2 + Y*Y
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
            if _j:
                _j = 0; continue
            _p1 = 200
        if _p1 == 200:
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
            CNORM = ONE/sqrt((L1 + L1 + ONE)*SUMUNI)
            SIGN1 = _sign(ONE, THRCOF_[oTHRCOF+NFIN])
            SIGN2 = _pow(-ONE, int(abs(L2 - L3 - M1) + EPS))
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
