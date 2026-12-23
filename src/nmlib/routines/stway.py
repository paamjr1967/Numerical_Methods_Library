from .._rt import _common, _io
from .stor1 import stor1

C_ML8SZ = _common('ML8SZ', 7)
C_ML15TO = _common('ML15TO', 29)
C_ML18JR = _common('ML18JR', 18)

def stway(_U, _V, _YHP, _INOUT, _STOWA):
    """Subsidiary to BVSUP"""
    INOUT = _INOUT[0][_INOUT[1]]
    KS = J = KSJ = KO = 0
    U_, oU_ = _U
    oU = oU_ - 1
    V_, oV_ = _V
    oV = oV_ - 1
    YHP_, oYHP_ = _YHP
    oYHP = oYHP_ - 1
    STOWA_, oSTOWA_ = _STOWA
    oSTOWA = oSTOWA_ - 1
    if INOUT != 1:
        KS = C_ML8SZ[6]*C_ML8SZ[5]
        stor1(_STOWA, _U, (STOWA_, oSTOWA+KS+1), _V, ([1], 0), ([0], 0), ([0], 0))
        KS = KS + C_ML8SZ[5]
        if C_ML18JR[14] != 0:
            for J in range(1, C_ML18JR[14] + 1):
                KSJ = KS + J
                STOWA_[oSTOWA+KSJ] = YHP_[oYHP+KSJ]
        KS = KS + C_ML18JR[14]
        STOWA_[oSTOWA+KS+1] = C_ML15TO[3]
        C_ML15TO[23] = C_ML15TO[25]
        if C_ML15TO[7] == C_ML15TO[3]:
            C_ML15TO[23] = C_ML15TO[25] + 1
        return
    KS = C_ML8SZ[6]*C_ML8SZ[5]
    stor1(_YHP, _STOWA, (YHP_, oYHP+KS+1), (STOWA_, oSTOWA+KS+1), ([1], 0), ([0], 0), ([0], 0))
    KS = KS + C_ML8SZ[5]
    if C_ML18JR[14] != 0:
        for J in range(1, C_ML18JR[14] + 1):
            KSJ = KS + J
            YHP_[oYHP+KSJ] = STOWA_[oSTOWA+KSJ]
    KS = KS + C_ML18JR[14]
    C_ML15TO[3] = STOWA_[oSTOWA+KS+1]
    C_ML15TO[8] = 0
    KO = C_ML15TO[25] - C_ML15TO[23]
    C_ML15TO[25] = C_ML15TO[23]
    if C_ML18JR[7] == 0 or KO == 0:
        return
    for K in range(1, KO + 1):
        _io.backspace(C_ML18JR[8])
    return
