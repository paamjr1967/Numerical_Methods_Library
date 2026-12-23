from .dpchst import dpchst
from .xermsg import xermsg

THREE = 3.0
ZERO = 0.0

def dpchim(_N, _X, _F, _D, _INCFD, _IERR):
    """Set derivatives needed to determine a monotone piecewise cubic Hermite interpolant to given data.  Boundary values are provided which are compatible with monotonicity.  The interpolant will have an extremum at each point where mono- tonicity switches direction.  (See DPCHIC if user control is desired over boundary or switch conditions.)"""
    N = _N[0][_N[1]]
    INCFD = _INCFD[0][_INCFD[1]]
    IERR_, oIERR = _IERR
    I = NLESS1 = 0
    DEL1 = DEL2 = DMAX = DMIN = DRAT1 = DRAT2 = DSAVE = H1 = H2 = HSUM = HSUMT3 = W1 = 0.0
    W2 = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    F_, oF_ = _F
    s1F = INCFD
    oF = oF_ - s1F - 1
    D_, oD_ = _D
    s1D = INCFD
    oD = oD_ - s1D - 1
    _j = 0
    if N < 2:
        IERR_[oIERR] = -1
        xermsg((['SLATEC'], 0), (['DPCHIM'], 0), (['NUMBER OF DATA POINTS LESS THAN TWO'], 0), _IERR, ([1], 0))
        return
    if INCFD < 1:
        IERR_[oIERR] = -2
        xermsg((['SLATEC'], 0), (['DPCHIM'], 0), (['INCREMENT LESS THAN ONE'], 0), _IERR, ([1], 0))
        return
    for I in range(2, N + 1):
        if X_[oX+I] <= X_[oX+I-1]:
            IERR_[oIERR] = -3
            xermsg((['SLATEC'], 0), (['DPCHIM'], 0), (['X-ARRAY NOT STRICTLY INCREASING'], 0), _IERR, ([1], 0))
            return
    IERR_[oIERR] = 0
    NLESS1 = N - 1
    H1 = X_[oX+2] - X_[oX+1]
    DEL1 = (F_[oF+2*s1F+1] - F_[oF+s1F+1])/H1
    DSAVE = DEL1
    if not NLESS1 > 1:
        D_[oD+s1D+1] = DEL1
        D_[oD+N*s1D+1] = DEL1
        return
    H2 = X_[oX+3] - X_[oX+2]
    DEL2 = (F_[oF+3*s1F+1] - F_[oF+2*s1F+1])/H2
    HSUM = H1 + H2
    W1 = (H1 + HSUM)/HSUM
    W2 = -(H1/HSUM)
    D_[oD+s1D+1] = W1*DEL1 + W2*DEL2
    if dpchst((D_, oD+s1D+1), ([DEL1], 0)) <= ZERO:
        D_[oD+s1D+1] = ZERO
    elif dpchst(([DEL1], 0), ([DEL2], 0)) < ZERO:
        DMAX = THREE*DEL1
        if abs(D_[oD+s1D+1]) > abs(DMAX):
            D_[oD+s1D+1] = DMAX
    for I in range(2, NLESS1 + 1):
        _p1 = 0
        while True:
            if _p1 == 0:
                if I != 2:
                    H1 = H2
                    H2 = X_[oX+I+1] - X_[oX+I]
                    HSUM = H1 + H2
                    DEL1 = DEL2
                    DEL2 = (F_[oF+(I + 1)*s1F+1] - F_[oF+I*s1F+1])/H2
                D_[oD+I*s1D+1] = ZERO
                _t2 = dpchst(([DEL1], 0), ([DEL2], 0))
                if _t2 < 0:
                    _p1 = 42
                    continue
                if _t2 == 0:
                    _p1 = 41
                    continue
                _p1 = 45
                continue
            if _p1 == 41:
                if DEL2 == ZERO:
                    _j = 50
                    break
                if dpchst(([DSAVE], 0), ([DEL2], 0)) < ZERO:
                    IERR_[oIERR] = IERR_[oIERR] + 1
                DSAVE = DEL2
                _j = 50
                break
            if _p1 == 42:
                IERR_[oIERR] = IERR_[oIERR] + 1
                DSAVE = DEL2
                _j = 50
                break
            if _p1 == 45:
                HSUMT3 = HSUM + HSUM + HSUM
                W1 = (HSUM + H1)/HSUMT3
                W2 = (HSUM + H2)/HSUMT3
                DMAX = max(abs(DEL1), abs(DEL2))
                DMIN = min(abs(DEL1), abs(DEL2))
                DRAT1 = DEL1/DMAX
                DRAT2 = DEL2/DMAX
                D_[oD+I*s1D+1] = DMIN/(W1*DRAT1 + W2*DRAT2)
            break
        if _j:
            _j = 0; continue
    W1 = -(H2/HSUM)
    W2 = (H2 + HSUM)/HSUM
    D_[oD+N*s1D+1] = W1*DEL1 + W2*DEL2
    if dpchst((D_, oD+N*s1D+1), ([DEL2], 0)) <= ZERO:
        D_[oD+N*s1D+1] = ZERO
    elif dpchst(([DEL1], 0), ([DEL2], 0)) < ZERO:
        DMAX = THREE*DEL2
        if abs(D_[oD+N*s1D+1]) > abs(DMAX):
            D_[oD+N*s1D+1] = DMAX
    return
