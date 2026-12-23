from .._rt import _pad
from .dpchkt import dpchkt
from .xermsg import xermsg

def dpchbs(_N, _X, _F, _D, _INCFD, _KNOTYP, _NKNOTS, _T, _BCOEF, _NDIM, _KORD, _IERR):
    """Piecewise Cubic Hermite to B-Spline converter."""
    N = _N[0][_N[1]]
    INCFD = _INCFD[0][_INCFD[1]]
    KNOTYP = _KNOTYP[0][_KNOTYP[1]]
    NKNOTS_, oNKNOTS = _NKNOTS
    NDIM_, oNDIM = _NDIM
    KORD_, oKORD = _KORD
    IERR_, oIERR = _IERR
    K = KK = 0
    DOV3 = HNEW = HOLD = 0.0
    LIBNAM = SUBNAM = '        '
    X_, oX_ = _X
    oX = oX_ - 1
    F_, oF_ = _F
    s1F = INCFD
    oF = oF_ - s1F - 1
    D_, oD_ = _D
    s1D = INCFD
    oD = oD_ - s1D - 1
    T_, oT_ = _T
    oT = oT_ - 1
    BCOEF_, oBCOEF_ = _BCOEF
    oBCOEF = oBCOEF_ - 1
    NDIM_[oNDIM] = 2*N
    KORD_[oKORD] = 4
    IERR_[oIERR] = 0
    LIBNAM = _pad('SLATEC', 8)
    SUBNAM = _pad('DPCHBS', 8)
    if KNOTYP > 2:
        IERR_[oIERR] = -1
        xermsg(([LIBNAM], 0), ([SUBNAM], 0), (['KNOTYP GREATER THAN 2'], 0), _IERR, ([1], 0))
        return
    if KNOTYP < 0:
        if NKNOTS_[oNKNOTS] != NDIM_[oNDIM] + 4:
            IERR_[oIERR] = -2
            xermsg(([LIBNAM], 0), ([SUBNAM], 0), (['KNOTYP.LT.0 AND NKNOTS.NE.(2*N+4)'], 0), _IERR, ([1], 0))
            return
    else:
        NKNOTS_[oNKNOTS] = NDIM_[oNDIM] + 4
        dpchkt(_N, _X, _KNOTYP, _T)
    HNEW = T_[oT+3] - T_[oT+1]
    for K in range(1, N + 1):
        KK = 2*K
        HOLD = HNEW
        DOV3 = D_[oD+K*s1D+1]/3
        BCOEF_[oBCOEF+KK-1] = F_[oF+K*s1F+1] - HOLD*DOV3
        HNEW = T_[oT+KK+3] - T_[oT+KK+1]
        BCOEF_[oBCOEF+KK] = F_[oF+K*s1F+1] + HNEW*DOV3
    return
