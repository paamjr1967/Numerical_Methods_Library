from .._rt import _isign
from .dchfcm import dchfcm
from .xermsg import xermsg

def dpchcm(_N, _X, _F, _D, _INCFD, _SKIP, _ISMON, _IERR):
    """Check a cubic Hermite function for monotonicity."""
    N = _N[0][_N[1]]
    INCFD = _INCFD[0][_INCFD[1]]
    SKIP_, oSKIP = _SKIP
    IERR_, oIERR = _IERR
    I = NSEG = 0
    DELTA = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    F_, oF_ = _F
    s1F = INCFD
    oF = oF_ - s1F - 1
    D_, oD_ = _D
    s1D = INCFD
    oD = oD_ - s1D - 1
    ISMON_, oISMON_ = _ISMON
    oISMON = oISMON_ - 1
    if not SKIP_[oSKIP]:
        if N < 2:
            IERR_[oIERR] = -1
            xermsg((['SLATEC'], 0), (['DPCHCM'], 0), (['NUMBER OF DATA POINTS LESS THAN TWO'], 0), _IERR, ([1], 0))
            return
        if INCFD < 1:
            IERR_[oIERR] = -2
            xermsg((['SLATEC'], 0), (['DPCHCM'], 0), (['INCREMENT LESS THAN ONE'], 0), _IERR, ([1], 0))
            return
        for I in range(2, N + 1):
            if X_[oX+I] <= X_[oX+I-1]:
                IERR_[oIERR] = -3
                xermsg((['SLATEC'], 0), (['DPCHCM'], 0), (['X-ARRAY NOT STRICTLY INCREASING'], 0), _IERR, ([1], 0))
                return
        SKIP_[oSKIP] = True
    NSEG = N - 1
    for I in range(1, NSEG + 1):
        DELTA = (F_[oF+(I + 1)*s1F+1] - F_[oF+I*s1F+1])/(X_[oX+I+1] - X_[oX+I])
        ISMON_[oISMON+I] = dchfcm((D_, oD+I*s1D+1), (D_, oD+(I + 1)*s1D+1), ([DELTA], 0))
        if I == 1:
            ISMON_[oISMON+N] = ISMON_[oISMON+1]
        else:
            if ISMON_[oISMON+I] != ISMON_[oISMON+N] and ISMON_[oISMON+I] != 0 and ISMON_[oISMON+N] != 2:
                if ISMON_[oISMON+I] == 2 or ISMON_[oISMON+N] == 0:
                    ISMON_[oISMON+N] = ISMON_[oISMON+I]
                elif ISMON_[oISMON+I]*ISMON_[oISMON+N] < 0:
                    ISMON_[oISMON+N] = 2
                else:
                    ISMON_[oISMON+N] = _isign(3, ISMON_[oISMON+N])
    IERR_[oIERR] = 0
    return
