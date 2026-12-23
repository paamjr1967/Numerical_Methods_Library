from .lssods import lssods

def sods(_A, _X, _B, _NEQ, _NUK, _NRDA, _IFLAG, _WORK, _IWORK):
    """Subsidiary to BVSUP"""
    NEQ = _NEQ[0][_NEQ[1]]
    NUK = _NUK[0][_NUK[1]]
    NRDA = _NRDA[0][_NRDA[1]]
    IFLAG_, oIFLAG = _IFLAG
    ITER_ = [0]
    IS = IP = KS = KD = KZ = KV = KT = KC = 0
    A_, oA_ = _A
    s1A = NRDA
    oA = oA_ - s1A - 1
    X_, oX_ = _X
    oX = oX_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    ITER_[0] = 0
    IS = 2
    IP = 3
    KS = 2
    KD = 3
    KZ = KD + NUK
    KV = KZ + NUK
    KT = KV + NUK
    KC = KT + NUK
    lssods(_A, _X, _B, _NEQ, _NUK, _NRDA, _IFLAG, (IWORK_, oIWORK+1), (IWORK_, oIWORK+IS), _A, (WORK_, oWORK+KD), (IWORK_, oIWORK+IP), (ITER_, 0), (WORK_, oWORK+1), (WORK_, oWORK+KS), (WORK_, oWORK+KZ), _B, (WORK_, oWORK+KV), (WORK_, oWORK+KT), (WORK_, oWORK+KC))
    return
