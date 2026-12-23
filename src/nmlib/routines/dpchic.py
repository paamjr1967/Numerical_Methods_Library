from .dpchce import dpchce
from .dpchci import dpchci
from .dpchcs import dpchcs
from .xermsg import xermsg

ZERO = 0.0

def dpchic(_IC, _VC, _SWITCH, _N, _X, _F, _D, _INCFD, _WK, _NWK, _IERR):
    """Set derivatives needed to determine a piecewise monotone piecewise cubic Hermite interpolant to given data. User control is available over boundary conditions and/or treatment of points where monotonicity switches direction."""
    SWITCH = _SWITCH[0][_SWITCH[1]]
    N = _N[0][_N[1]]
    INCFD = _INCFD[0][_INCFD[1]]
    NWK = _NWK[0][_NWK[1]]
    IERR_, oIERR = _IERR
    I = IBEG = IEND = NLESS1 = 0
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
    oWK = oWK_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            if N < 2:
                IERR_[oIERR] = -1
                xermsg((['SLATEC'], 0), (['DPCHIC'], 0), (['NUMBER OF DATA POINTS LESS THAN TWO'], 0), _IERR, ([1], 0))
                return
            if INCFD < 1:
                IERR_[oIERR] = -2
                xermsg((['SLATEC'], 0), (['DPCHIC'], 0), (['INCREMENT LESS THAN ONE'], 0), _IERR, ([1], 0))
                return
            for I in range(2, N + 1):
                if X_[oX+I] <= X_[oX+I-1]:
                    IERR_[oIERR] = -3
                    xermsg((['SLATEC'], 0), (['DPCHIC'], 0), (['X-ARRAY NOT STRICTLY INCREASING'], 0), _IERR, ([1], 0))
                    return
            IBEG = IC_[oIC+1]
            IEND = IC_[oIC+2]
            IERR_[oIERR] = 0
            if abs(IBEG) > 5:
                IERR_[oIERR] = IERR_[oIERR] - 1
            if abs(IEND) > 5:
                IERR_[oIERR] = IERR_[oIERR] - 2
            if IERR_[oIERR] < 0:
                IERR_[oIERR] = IERR_[oIERR] - 3
                xermsg((['SLATEC'], 0), (['DPCHIC'], 0), (['IC OUT OF RANGE'], 0), _IERR, ([1], 0))
                return
            NLESS1 = N - 1
            if NWK < 2*NLESS1:
                IERR_[oIERR] = -7
                xermsg((['SLATEC'], 0), (['DPCHIC'], 0), (['WORK ARRAY TOO SMALL'], 0), _IERR, ([1], 0))
                return
            for I in range(1, NLESS1 + 1):
                WK_[oWK+I] = X_[oX+I+1] - X_[oX+I]
                WK_[oWK+NLESS1 + I] = (F_[oF+(I + 1)*s1F+1] - F_[oF+I*s1F+1])/WK_[oWK+I]
            if not NLESS1 > 1:
                D_[oD+s1D+1] = WK_[oWK+2]
                D_[oD+N*s1D+1] = WK_[oWK+2]
            else:
                dpchci(_N, (WK_, oWK+1), (WK_, oWK+N), _D, _INCFD)
                if SWITCH == ZERO:
                    _p1 = 3000
                    continue
                dpchcs(_SWITCH, _N, (WK_, oWK+1), (WK_, oWK+N), _D, _INCFD, _IERR)
                if IERR_[oIERR] != 0:
                    IERR_[oIERR] = -8
                    xermsg((['SLATEC'], 0), (['DPCHIC'], 0), (['ERROR RETURN FROM DPCHCS'], 0), _IERR, ([1], 0))
                    return
            _p1 = 3000
        if _p1 == 3000:
            if IBEG == 0 and IEND == 0:
                return
            dpchce(_IC, _VC, _N, _X, (WK_, oWK+1), (WK_, oWK+N), _D, _INCFD, _IERR)
            if IERR_[oIERR] < 0:
                IERR_[oIERR] = -9
                xermsg((['SLATEC'], 0), (['DPCHIC'], 0), (['ERROR RETURN FROM DPCHCE'], 0), _IERR, ([1], 0))
                return
            return
        break
