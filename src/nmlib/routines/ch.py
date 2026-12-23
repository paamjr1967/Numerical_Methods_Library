from .htribk import htribk
from .htridi import htridi
from .tql2 import tql2
from .tqlrat import tqlrat

def ch(_NM, _N, _AR, _AI, _W, _MATZ, _ZR, _ZI, _FV1, _FV2, _FM1, _IERR):
    """Compute the eigenvalues and, optionally, the eigenvectors of a complex Hermitian matrix."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    MATZ = _MATZ[0][_MATZ[1]]
    IERR_, oIERR = _IERR
    I = J = 0
    AR_, oAR_ = _AR
    s1AR = NM
    oAR = oAR_ - s1AR - 1
    AI_, oAI_ = _AI
    s1AI = NM
    oAI = oAI_ - s1AI - 1
    W_, oW_ = _W
    oW = oW_ - 1
    ZR_, oZR_ = _ZR
    s1ZR = NM
    oZR = oZR_ - s1ZR - 1
    ZI_, oZI_ = _ZI
    s1ZI = NM
    oZI = oZI_ - s1ZI - 1
    FV1_, oFV1_ = _FV1
    oFV1 = oFV1_ - 1
    FV2_, oFV2_ = _FV2
    oFV2 = oFV2_ - 1
    FM1_, oFM1_ = _FM1
    oFM1 = oFM1_ - 3
    if N <= NM:
        htridi(_NM, _N, _AR, _AI, _W, _FV1, _FV2, _FM1)
        if MATZ != 0:
            for I in range(1, N + 1):
                for J in range(1, N + 1):
                    ZR_[oZR+J+I*s1ZR] = 0.0
                ZR_[oZR+I+I*s1ZR] = 1.0
            tql2(_NM, _N, _W, _FV1, _ZR, _IERR)
            if IERR_[oIERR] != 0:
                return
            htribk(_NM, _N, _AR, _AI, _FM1, _N, _ZR, _ZI)
            return
        tqlrat(_N, _W, _FV2, _IERR)
        return
    IERR_[oIERR] = 10*N
    return
