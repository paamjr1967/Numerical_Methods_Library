from .dlssud import dlssud

def dsuds(_A, _X, _B, _NEQ, _NUK, _NRDA, _IFLAG, _MLSO, _WORK, _IWORK):
    """Subsidiary to DBVSUP"""
    NEQ = _NEQ[0][_NEQ[1]]
    NUK = _NUK[0][_NUK[1]]
    NRDA = _NRDA[0][_NRDA[1]]
    IFLAG_, oIFLAG = _IFLAG
    MLSO = _MLSO[0][_MLSO[1]]
    IL = IP = IS = KS = KT = KU = KV = 0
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
    IS = 2
    IP = 3
    IL = IP + NEQ
    KV = 1 + NEQ
    KT = KV + NEQ
    KS = KT + NEQ
    KU = KS + NUK
    dlssud(_A, _X, _B, _NEQ, _NUK, _NRDA, (WORK_, oWORK+KU), _NUK, _IFLAG, _MLSO, (IWORK_, oIWORK+1), (IWORK_, oIWORK+IS), _A, (WORK_, oWORK+1), (IWORK_, oIWORK+IP), _B, (WORK_, oWORK+KV), (WORK_, oWORK+KT), (IWORK_, oIWORK+IL), (WORK_, oWORK+KS))
    return
