from .figi import figi
from .figi2 import figi2
from .imtql1 import imtql1
from .imtql2 import imtql2

def rt(_NM, _N, _A, _W, _MATZ, _Z, _FV1, _IERR):
    """Compute the eigenvalues and eigenvectors of a special real tridiagonal matrix."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    MATZ = _MATZ[0][_MATZ[1]]
    IERR_, oIERR = _IERR
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    W_, oW_ = _W
    oW = oW_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    FV1_, oFV1_ = _FV1
    oFV1 = oFV1_ - 1
    if N <= NM:
        if MATZ != 0:
            figi2(_NM, _N, _A, _W, _FV1, _Z, _IERR)
            if IERR_[oIERR] != 0:
                return
            imtql2(_NM, _N, _W, _FV1, _Z, _IERR)
            return
        figi(_NM, _N, _A, _W, _FV1, _FV1, _IERR)
        if IERR_[oIERR] > 0:
            return
        imtql1(_N, _W, _FV1, _IERR)
        return
    IERR_[oIERR] = 10*N
    return
