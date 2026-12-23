from .._rt import _idiv
from .tql2 import tql2
from .tqlrat import tqlrat
from .trbak3 import trbak3
from .tred3 import tred3

def rsp(_NM, _N, _NV, _A, _W, _MATZ, _Z, _FV1, _FV2, _IERR):
    """Compute the eigenvalues and, optionally, the eigenvectors of a real symmetric matrix packed into a one dimensional array."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    NV = _NV[0][_NV[1]]
    MATZ = _MATZ[0][_MATZ[1]]
    IERR_, oIERR = _IERR
    I = J = 0
    A_, oA_ = _A
    oA = oA_ - 1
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
        if NV >= _idiv(N*(N + 1), 2):
            tred3(_N, _NV, _A, _W, _FV1, _FV2)
            if MATZ != 0:
                for I in range(1, N + 1):
                    for J in range(1, N + 1):
                        Z_[oZ+J+I*s1Z] = 0.0
                    Z_[oZ+I+I*s1Z] = 1.0
                tql2(_NM, _N, _W, _FV1, _Z, _IERR)
                if IERR_[oIERR] != 0:
                    return
                trbak3(_NM, _N, _NV, _A, _N, _Z)
                return
            tqlrat(_N, _W, _FV2, _IERR)
            return
        IERR_[oIERR] = 20*N
        return
    IERR_[oIERR] = 10*N
    return
