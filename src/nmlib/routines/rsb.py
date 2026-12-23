from .bandr import bandr
from .tql2 import tql2
from .tqlrat import tqlrat

def rsb(_NM, _N, _MB, _A, _W, _MATZ, _Z, _FV1, _FV2, _IERR):
    """Compute the eigenvalues and, optionally, the eigenvectors of a symmetric band matrix."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    MB = _MB[0][_MB[1]]
    MATZ = _MATZ[0][_MATZ[1]]
    IERR_, oIERR = _IERR
    TF = False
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
    FV2_, oFV2_ = _FV2
    oFV2 = oFV2_ - 1
    if N <= NM:
        if MB > 0:
            if MB <= N:
                if MATZ != 0:
                    TF = True
                    bandr(_NM, _N, _MB, _A, _W, _FV1, _FV1, ([TF], 0), _Z)
                    tql2(_NM, _N, _W, _FV1, _Z, _IERR)
                    return
                TF = False
                bandr(_NM, _N, _MB, _A, _W, _FV1, _FV2, ([TF], 0), _Z)
                tqlrat(_N, _W, _FV2, _IERR)
                return
            IERR_[oIERR] = 12*N
            return
        IERR_[oIERR] = 12*N
        return
    IERR_[oIERR] = 10*N
    return
