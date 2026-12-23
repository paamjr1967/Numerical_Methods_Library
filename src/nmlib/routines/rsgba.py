from .rebakb import rebakb
from .reduc2 import reduc2
from .tql2 import tql2
from .tqlrat import tqlrat
from .tred1 import tred1
from .tred2 import tred2

def rsgba(_NM, _N, _A, _B, _W, _MATZ, _Z, _FV1, _FV2, _IERR):
    """Compute the eigenvalues and, optionally, the eigenvectors of a symmetric generalized eigenproblem."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    MATZ = _MATZ[0][_MATZ[1]]
    IERR_, oIERR = _IERR
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    B_, oB_ = _B
    s1B = NM
    oB = oB_ - s1B - 1
    W_, oW_ = _W
    oW = oW_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    FV1_, oFV1_ = _FV1
    oFV1 = oFV1_ - 1
    FV2_, oFV2_ = _FV2
    oFV2 = oFV2_ - 1
    if N <= NM:
        reduc2(_NM, _N, _A, _B, _FV2, _IERR)
        if IERR_[oIERR] != 0:
            return
        if MATZ != 0:
            tred2(_NM, _N, _A, _W, _FV1, _Z)
            tql2(_NM, _N, _W, _FV1, _Z, _IERR)
            if IERR_[oIERR] != 0:
                return
            rebakb(_NM, _N, _B, _FV2, _N, _Z)
            return
        tred1(_NM, _N, _A, _W, _FV1, _FV2)
        tqlrat(_N, _W, _FV2, _IERR)
        return
    IERR_[oIERR] = 10*N
    return
