from .dpchdf import dpchdf
from .dpchst import dpchst
from .xermsg import xermsg

HALF = 0.5
THREE = 3.0
TWO = 2.0
ZERO = 0.0

def dpchce(_IC, _VC, _N, _X, _H, _SLOPE, _D, _INCFD, _IERR):
    """Set boundary conditions for DPCHIC"""
    N = _N[0][_N[1]]
    INCFD = _INCFD[0][_INCFD[1]]
    IERR_, oIERR = _IERR
    IERF_ = [0]
    IBEG = IEND = INDEX = J = K = 0
    IC_, oIC_ = _IC
    oIC = oIC_ - 1
    VC_, oVC_ = _VC
    oVC = oVC_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    H_, oH_ = _H
    oH = oH_ - 1
    SLOPE_, oSLOPE_ = _SLOPE
    oSLOPE = oSLOPE_ - 1
    D_, oD_ = _D
    s1D = INCFD
    oD = oD_ - s1D - 1
    STEMP = [0.0, 0.0, 0.0]
    XTEMP = [0.0, 0.0, 0.0, 0.0]
    _p1 = 0
    while True:
        if _p1 == 0:
            IBEG = IC_[oIC+1]
            IEND = IC_[oIC+2]
            IERR_[oIERR] = 0
            if abs(IBEG) > N:
                IBEG = 0
            if abs(IEND) > N:
                IEND = 0
            if IBEG != 0:
                K = abs(IBEG)
                if K == 1:
                    D_[oD+s1D+1] = VC_[oVC+1]
                elif K == 2:
                    D_[oD+s1D+1] = HALF*(THREE*SLOPE_[oSLOPE+1] - D_[oD+2*s1D+1] - HALF*VC_[oVC+1]*H_[oH+1])
                elif K < 5:
                    for J in range(1, K + 1):
                        INDEX = K - J + 1
                        XTEMP[J-1] = X_[oX+INDEX]
                        if J < K:
                            STEMP[J-1] = SLOPE_[oSLOPE+INDEX-1]
                    D_[oD+s1D+1] = dpchdf(([K], 0), (XTEMP, 0), (STEMP, 0), (IERF_, 0))
                    if IERF_[0] != 0:
                        _p1 = 5001
                        continue
                else:
                    D_[oD+s1D+1] = (THREE*(H_[oH+1]*SLOPE_[oSLOPE+2] + H_[oH+2]*SLOPE_[oSLOPE+1]) - TWO*(H_[oH+1] + H_[oH+2])*D_[oD+2*s1D+1] - H_[oH+1]*D_[oD+3*s1D+1])/H_[oH+2]
                if IBEG > 0:
                    _p1 = 2000
                    continue
                if SLOPE_[oSLOPE+1] == ZERO:
                    if D_[oD+s1D+1] != ZERO:
                        D_[oD+s1D+1] = ZERO
                        IERR_[oIERR] = IERR_[oIERR] + 1
                elif dpchst((D_, oD+s1D+1), (SLOPE_, oSLOPE+1)) < ZERO:
                    D_[oD+s1D+1] = ZERO
                    IERR_[oIERR] = IERR_[oIERR] + 1
                elif abs(D_[oD+s1D+1]) > THREE*abs(SLOPE_[oSLOPE+1]):
                    D_[oD+s1D+1] = THREE*SLOPE_[oSLOPE+1]
                    IERR_[oIERR] = IERR_[oIERR] + 1
            _p1 = 2000
        if _p1 == 2000:
            if IEND == 0:
                return
            K = abs(IEND)
            if K == 1:
                D_[oD+N*s1D+1] = VC_[oVC+2]
            elif K == 2:
                D_[oD+N*s1D+1] = HALF*(THREE*SLOPE_[oSLOPE+N-1] - D_[oD+(N - 1)*s1D+1] + HALF*VC_[oVC+2]*H_[oH+N-1])
            elif K < 5:
                for J in range(1, K + 1):
                    INDEX = N - K + J
                    XTEMP[J-1] = X_[oX+INDEX]
                    if J < K:
                        STEMP[J-1] = SLOPE_[oSLOPE+INDEX]
                D_[oD+N*s1D+1] = dpchdf(([K], 0), (XTEMP, 0), (STEMP, 0), (IERF_, 0))
                if IERF_[0] != 0:
                    _p1 = 5001
                    continue
            else:
                D_[oD+N*s1D+1] = (THREE*(H_[oH+N-1]*SLOPE_[oSLOPE+N-2] + H_[oH+N-2]*SLOPE_[oSLOPE+N-1]) - TWO*(H_[oH+N-1] + H_[oH+N-2])*D_[oD+(N - 1)*s1D+1] - H_[oH+N-1]*D_[oD+(N - 2)*s1D+1])/H_[oH+N-2]
            if IEND > 0:
                return
            if SLOPE_[oSLOPE+N-1] == ZERO:
                if D_[oD+N*s1D+1] != ZERO:
                    D_[oD+N*s1D+1] = ZERO
                    IERR_[oIERR] = IERR_[oIERR] + 2
            elif dpchst((D_, oD+N*s1D+1), (SLOPE_, oSLOPE+N-1)) < ZERO:
                D_[oD+N*s1D+1] = ZERO
                IERR_[oIERR] = IERR_[oIERR] + 2
            elif abs(D_[oD+N*s1D+1]) > THREE*abs(SLOPE_[oSLOPE+N-1]):
                D_[oD+N*s1D+1] = THREE*SLOPE_[oSLOPE+N-1]
                IERR_[oIERR] = IERR_[oIERR] + 2
            return
        if _p1 == 5001:
            IERR_[oIERR] = -1
            xermsg((['SLATEC'], 0), (['DPCHCE'], 0), (['ERROR RETURN FROM DPCHDF'], 0), _IERR, ([1], 0))
            return
        break
