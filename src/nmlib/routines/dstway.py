from .._rt import _common, _io
from .dstor1 import dstor1

C_DML8SZ = _common('DML8SZ', 7)
C_DML15T = _common('DML15T', 29)
C_DML18J = _common('DML18J', 18)

def dstway(_U, _V, _YHP, _INOUT, _STOWA):
    """Subsidiary to DBVSUP"""
    INOUT = _INOUT[0][_INOUT[1]]
    J = KO = KS = KSJ = 0
    U_, oU_ = _U
    oU = oU_ - 1
    V_, oV_ = _V
    oV = oV_ - 1
    YHP_, oYHP_ = _YHP
    oYHP = oYHP_ - 1
    STOWA_, oSTOWA_ = _STOWA
    oSTOWA = oSTOWA_ - 1
    if INOUT != 1:
        KS = C_DML8SZ[6]*C_DML8SZ[5]
        dstor1(_STOWA, _U, (STOWA_, oSTOWA+KS+1), _V, ([1], 0), ([0], 0), ([0], 0))
        KS = KS + C_DML8SZ[5]
        if not C_DML18J[14] < 1:
            for J in range(1, C_DML18J[14] + 1):
                KSJ = KS + J
                STOWA_[oSTOWA+KSJ] = YHP_[oYHP+KSJ]
        KS = KS + C_DML18J[14]
        STOWA_[oSTOWA+KS+1] = C_DML15T[3]
        C_DML15T[23] = C_DML15T[25]
        if C_DML15T[7] == C_DML15T[3]:
            C_DML15T[23] = C_DML15T[25] + 1
        return
    KS = C_DML8SZ[6]*C_DML8SZ[5]
    dstor1(_YHP, _STOWA, (YHP_, oYHP+KS+1), (STOWA_, oSTOWA+KS+1), ([1], 0), ([0], 0), ([0], 0))
    KS = KS + C_DML8SZ[5]
    if not C_DML18J[14] < 1:
        for J in range(1, C_DML18J[14] + 1):
            KSJ = KS + J
            YHP_[oYHP+KSJ] = STOWA_[oSTOWA+KSJ]
    KS = KS + C_DML18J[14]
    C_DML15T[3] = STOWA_[oSTOWA+KS+1]
    C_DML15T[8] = 0
    KO = C_DML15T[25] - C_DML15T[23]
    C_DML15T[25] = C_DML15T[23]
    if C_DML18J[7] == 0 or KO == 0:
        return
    for K in range(1, KO + 1):
        _io.backspace(C_DML18J[8])
    return
