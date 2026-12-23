from .balanc import balanc
from .balbak import balbak
from .elmhes import elmhes
from .eltran import eltran
from .hqr import hqr
from .hqr2 import hqr2

def rg(_NM, _N, _A, _WR, _WI, _MATZ, _Z, _IV1, _FV1, _IERR):
    """Compute the eigenvalues and, optionally, the eigenvectors of a real general matrix."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    MATZ = _MATZ[0][_MATZ[1]]
    IERR_, oIERR = _IERR
    IS1_ = [0]
    IS2_ = [0]
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    WR_, oWR_ = _WR
    oWR = oWR_ - 1
    WI_, oWI_ = _WI
    oWI = oWI_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    IV1_, oIV1_ = _IV1
    oIV1 = oIV1_ - 1
    FV1_, oFV1_ = _FV1
    oFV1 = oFV1_ - 1
    if N <= NM:
        balanc(_NM, _N, _A, (IS1_, 0), (IS2_, 0), _FV1)
        elmhes(_NM, _N, (IS1_, 0), (IS2_, 0), _A, _IV1)
        if MATZ != 0:
            eltran(_NM, _N, (IS1_, 0), (IS2_, 0), _A, _IV1, _Z)
            hqr2(_NM, _N, (IS1_, 0), (IS2_, 0), _A, _WR, _WI, _Z, _IERR)
            if IERR_[oIERR] != 0:
                return
            balbak(_NM, _N, (IS1_, 0), (IS2_, 0), _FV1, _N, _Z)
            return
        hqr(_NM, _N, (IS1_, 0), (IS2_, 0), _A, _WR, _WI, _IERR)
        return
    IERR_[oIERR] = 10*N
    return
