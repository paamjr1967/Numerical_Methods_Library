from .cbabk2 import cbabk2
from .cbal import cbal
from .comqr import comqr
from .comqr2 import comqr2
from .corth import corth

def cg(_NM, _N, _AR, _AI, _WR, _WI, _MATZ, _ZR, _ZI, _FV1, _FV2, _FV3, _IERR):
    """Compute the eigenvalues and, optionally, the eigenvectors of a complex general matrix."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    MATZ = _MATZ[0][_MATZ[1]]
    IERR_, oIERR = _IERR
    IS1_ = [0]
    IS2_ = [0]
    AR_, oAR_ = _AR
    s1AR = NM
    oAR = oAR_ - s1AR - 1
    AI_, oAI_ = _AI
    s1AI = NM
    oAI = oAI_ - s1AI - 1
    WR_, oWR_ = _WR
    oWR = oWR_ - 1
    WI_, oWI_ = _WI
    oWI = oWI_ - 1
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
    FV3_, oFV3_ = _FV3
    oFV3 = oFV3_ - 1
    if N <= NM:
        cbal(_NM, _N, _AR, _AI, (IS1_, 0), (IS2_, 0), _FV1)
        corth(_NM, _N, (IS1_, 0), (IS2_, 0), _AR, _AI, _FV2, _FV3)
        if MATZ != 0:
            comqr2(_NM, _N, (IS1_, 0), (IS2_, 0), _FV2, _FV3, _AR, _AI, _WR, _WI, _ZR, _ZI, _IERR)
            if IERR_[oIERR] != 0:
                return
            cbabk2(_NM, _N, (IS1_, 0), (IS2_, 0), _FV1, _N, _ZR, _ZI)
            return
        comqr(_NM, _N, (IS1_, 0), (IS2_, 0), _AR, _AI, _WR, _WI, _IERR)
        return
    IERR_[oIERR] = 10*N
    return
