from .dpchdf import dpchdf
from .xermsg import xermsg

HALF = 0.5
ONE = 1.0
THREE = 3.0
TWO = 2.0
ZERO = 0.0

def dpchsp(_IC, _VC, _N, _X, _F, _D, _INCFD, _WK, _NWK, _IERR):
    """Set derivatives needed to determine the Hermite represen- tation of the cubic spline interpolant to given data, with specified boundary conditions."""
    N = _N[0][_N[1]]
    INCFD = _INCFD[0][_INCFD[1]]
    NWK = _NWK[0][_NWK[1]]
    IERR_, oIERR = _IERR
    IBEG = IEND = INDEX = J = NM1 = 0
    G = 0.0
    IC_, oIC_ = _IC
    oIC = oIC_ - 1
    VC_, oVC_ = _VC
    oVC = oVC_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    F_, oF_ = _F
    s1F = INCFD
    oF = oF_ - s1F - 1
    D_, oD_ = _D
    s1D = INCFD
    oD = oD_ - s1D - 1
    WK_, oWK_ = _WK
    oWK = oWK_ - 3
    STEMP = [0.0, 0.0, 0.0]
    XTEMP = [0.0, 0.0, 0.0, 0.0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if N < 2:
                IERR_[oIERR] = -1
                xermsg((['SLATEC'], 0), (['DPCHSP'], 0), (['NUMBER OF DATA POINTS LESS THAN TWO'], 0), _IERR, ([1], 0))
                return
            if INCFD < 1:
                IERR_[oIERR] = -2
                xermsg((['SLATEC'], 0), (['DPCHSP'], 0), (['INCREMENT LESS THAN ONE'], 0), _IERR, ([1], 0))
                return
            for J in range(2, N + 1):
                if X_[oX+J] <= X_[oX+J-1]:
                    IERR_[oIERR] = -3
                    xermsg((['SLATEC'], 0), (['DPCHSP'], 0), (['X-ARRAY NOT STRICTLY INCREASING'], 0), _IERR, ([1], 0))
                    return
            IBEG = IC_[oIC+1]
            IEND = IC_[oIC+2]
            IERR_[oIERR] = 0
            if IBEG < 0 or IBEG > 4:
                IERR_[oIERR] = IERR_[oIERR] - 1
            if IEND < 0 or IEND > 4:
                IERR_[oIERR] = IERR_[oIERR] - 2
            if IERR_[oIERR] < 0:
                IERR_[oIERR] = IERR_[oIERR] - 3
                xermsg((['SLATEC'], 0), (['DPCHSP'], 0), (['IC OUT OF RANGE'], 0), _IERR, ([1], 0))
                return
            if NWK < 2*N:
                IERR_[oIERR] = -7
                xermsg((['SLATEC'], 0), (['DPCHSP'], 0), (['WORK ARRAY TOO SMALL'], 0), _IERR, ([1], 0))
                return
            for J in range(2, N + 1):
                WK_[oWK+J*2+1] = X_[oX+J] - X_[oX+J-1]
                WK_[oWK+J*2+2] = (F_[oF+J*s1F+1] - F_[oF+(J - 1)*s1F+1])/WK_[oWK+J*2+1]
            if IBEG > N:
                IBEG = 0
            if IEND > N:
                IEND = 0
            if IBEG == 1 or IBEG == 2:
                D_[oD+s1D+1] = VC_[oVC+1]
            elif IBEG > 2:
                for J in range(1, IBEG + 1):
                    INDEX = IBEG - J + 1
                    XTEMP[J-1] = X_[oX+INDEX]
                    if J < IBEG:
                        STEMP[J-1] = WK_[oWK+INDEX*2+2]
                D_[oD+s1D+1] = dpchdf(([IBEG], 0), (XTEMP, 0), (STEMP, 0), _IERR)
                if IERR_[oIERR] != 0:
                    _p1 = 5009
                    continue
                IBEG = 1
            if IEND == 1 or IEND == 2:
                D_[oD+N*s1D+1] = VC_[oVC+2]
            elif IEND > 2:
                for J in range(1, IEND + 1):
                    INDEX = N - IEND + J
                    XTEMP[J-1] = X_[oX+INDEX]
                    if J < IEND:
                        STEMP[J-1] = WK_[oWK+INDEX*2+4]
                D_[oD+N*s1D+1] = dpchdf(([IEND], 0), (XTEMP, 0), (STEMP, 0), _IERR)
                if IERR_[oIERR] != 0:
                    _p1 = 5009
                    continue
                IEND = 1
            if IBEG == 0:
                if N == 2:
                    WK_[oWK+4] = ONE
                    WK_[oWK+3] = ONE
                    D_[oD+s1D+1] = TWO*WK_[oWK+6]
                else:
                    WK_[oWK+4] = WK_[oWK+7]
                    WK_[oWK+3] = WK_[oWK+5] + WK_[oWK+7]
                    D_[oD+s1D+1] = ((WK_[oWK+5] + TWO*WK_[oWK+3])*WK_[oWK+6]*WK_[oWK+7] + WK_[oWK+5]**2*WK_[oWK+8])/WK_[oWK+3]
            elif IBEG == 1:
                WK_[oWK+4] = ONE
                WK_[oWK+3] = ZERO
            else:
                WK_[oWK+4] = TWO
                WK_[oWK+3] = ONE
                D_[oD+s1D+1] = THREE*WK_[oWK+6] - HALF*WK_[oWK+5]*D_[oD+s1D+1]
            NM1 = N - 1
            if NM1 > 1:
                for J in range(2, NM1 + 1):
                    if WK_[oWK+J*2] == ZERO:
                        _p1 = 5008
                        _j = 5008
                        break
                    G = -(WK_[oWK+J*2+3]/WK_[oWK+J*2])
                    D_[oD+J*s1D+1] = G*D_[oD+(J - 1)*s1D+1] + THREE*(WK_[oWK+J*2+1]*WK_[oWK+J*2+4] + WK_[oWK+J*2+3]*WK_[oWK+J*2+2])
                    WK_[oWK+J*2+2] = G*WK_[oWK+J*2-1] + TWO*(WK_[oWK+J*2+1] + WK_[oWK+J*2+3])
                if _j:
                    _j = 0; continue
            if IEND != 1:
                if IEND == 0:
                    if N == 2 and IBEG == 0:
                        D_[oD+2*s1D+1] = WK_[oWK+6]
                        _p1 = 30
                        continue
                    elif N == 2 or N == 3 and IBEG == 0:
                        D_[oD+N*s1D+1] = TWO*WK_[oWK+N*2+2]
                        WK_[oWK+N*2+2] = ONE
                        if WK_[oWK+N*2] == ZERO:
                            _p1 = 5008
                            continue
                        G = -(ONE/WK_[oWK+N*2])
                    else:
                        G = WK_[oWK+N*2-1] + WK_[oWK+N*2+1]
                        D_[oD+N*s1D+1] = ((WK_[oWK+N*2+1] + TWO*G)*WK_[oWK+N*2+2]*WK_[oWK+N*2-1] + WK_[oWK+N*2+1]**2*(F_[oF+(N - 1)*s1F+1] - F_[oF+(N - 2)*s1F+1])/WK_[oWK+N*2-1])/G
                        if WK_[oWK+N*2] == ZERO:
                            _p1 = 5008
                            continue
                        G = -(G/WK_[oWK+N*2])
                        WK_[oWK+N*2+2] = WK_[oWK+N*2-1]
                else:
                    D_[oD+N*s1D+1] = THREE*WK_[oWK+N*2+2] + HALF*WK_[oWK+N*2+1]*D_[oD+N*s1D+1]
                    WK_[oWK+N*2+2] = TWO
                    if WK_[oWK+N*2] == ZERO:
                        _p1 = 5008
                        continue
                    G = -(ONE/WK_[oWK+N*2])
                WK_[oWK+N*2+2] = G*WK_[oWK+N*2-1] + WK_[oWK+N*2+2]
                if WK_[oWK+N*2+2] == ZERO:
                    _p1 = 5008
                    continue
                D_[oD+N*s1D+1] = (G*D_[oD+(N - 1)*s1D+1] + D_[oD+N*s1D+1])/WK_[oWK+N*2+2]
            _p1 = 30
        if _p1 == 30:
            for J in range(NM1, 0, -1):
                if WK_[oWK+J*2+2] == ZERO:
                    _p1 = 5008
                    _j = 5008
                    break
                D_[oD+J*s1D+1] = (D_[oD+J*s1D+1] - WK_[oWK+J*2+1]*D_[oD+(J + 1)*s1D+1])/WK_[oWK+J*2+2]
            if _j:
                _j = 0; continue
            return
        if _p1 == 5008:
            IERR_[oIERR] = -8
            xermsg((['SLATEC'], 0), (['DPCHSP'], 0), (['SINGULAR LINEAR SYSTEM'], 0), _IERR, ([1], 0))
            return
        if _p1 == 5009:
            IERR_[oIERR] = -9
            xermsg((['SLATEC'], 0), (['DPCHSP'], 0), (['ERROR RETURN FROM DPCHDF'], 0), _IERR, ([1], 0))
            return
        break
