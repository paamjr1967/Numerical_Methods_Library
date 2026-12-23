from .dllsia import dllsia
from .dulsia import dulsia

def dglss(_A, _MDA, _M, _N, _B, _MDB, _NB, _RNORM, _WORK, _LW, _IWORK, _LIW, _INFO):
    """Solve a linear least squares problems by performing a QR factorization of the input matrix using Householder transformations.  Emphasis is put on detecting possible rank deficiency."""
    MDA = _MDA[0][_MDA[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    MDB = _MDB[0][_MDB[1]]
    NB = _NB[0][_NB[1]]
    LW = _LW[0][_LW[1]]
    LIW = _LIW[0][_LIW[1]]
    INFO_, oINFO = _INFO
    RE_ = [0.0]
    AE_ = [0.0]
    KRANK_ = [0]
    KSURE_ = [0]
    KEY = MODE = NP = 0
    A_, oA_ = _A
    s1A = MDA
    oA = oA_ - s1A - 1
    B_, oB_ = _B
    s1B = MDB
    oB = oB_ - s1B - 1
    RNORM_, oRNORM_ = _RNORM
    oRNORM = oRNORM_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    RE_[0] = 0.0
    AE_[0] = 0.0
    KEY = 0
    MODE = 2
    NP = 0
    if M < N:
        dulsia(_A, _MDA, _M, _N, _B, _MDB, _NB, (RE_, 0), (AE_, 0), ([KEY], 0), ([MODE], 0), ([NP], 0), (KRANK_, 0), (KSURE_, 0), _RNORM, _WORK, _LW, _IWORK, _LIW, _INFO)
        if INFO_[oINFO] == -1:
            return
        INFO_[oINFO] = M - KRANK_[0]
        return
    dllsia(_A, _MDA, _M, _N, _B, _MDB, _NB, (RE_, 0), (AE_, 0), ([KEY], 0), ([MODE], 0), ([NP], 0), (KRANK_, 0), (KSURE_, 0), _RNORM, _WORK, _LW, _IWORK, _LIW, _INFO)
    if INFO_[oINFO] == -1:
        return
    INFO_[oINFO] = N - KRANK_[0]
    return
