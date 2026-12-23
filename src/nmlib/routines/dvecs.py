from .._rt import _common, _idiv
from .dmgsbv import dmgsbv

C_DML18J = _common('DML18J', 18)

def dvecs(_NCOMP, _LNFC, _YHP, _WORK, _IWORK, _INHOMO, _IFLAG):
    """Subsidiary to DBVSUP"""
    NCOMP = _NCOMP[0][_NCOMP[1]]
    LNFC_, oLNFC = _LNFC
    INHOMO = _INHOMO[0][_INHOMO[1]]
    IFLAG_, oIFLAG = _IFLAG
    NIV_ = [0]
    DUM_ = [0.0]
    IDP = K = KP = 0
    YHP_, oYHP_ = _YHP
    s1YHP = NCOMP
    oYHP = oYHP_ - s1YHP - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    if LNFC_[oLNFC] == 1:
        for K in range(1, NCOMP + 1):
            YHP_[oYHP+K+(LNFC_[oLNFC] + 1)*s1YHP] = YHP_[oYHP+K+(C_DML18J[16] + 1)*s1YHP]
        IFLAG_[oIFLAG] = 1
        return
    NIV_[0] = LNFC_[oLNFC]
    LNFC_[oLNFC] = 2*LNFC_[oLNFC]
    C_DML18J[16] = 2*C_DML18J[16]
    KP = LNFC_[oLNFC] + 2 + C_DML18J[16]
    IDP = C_DML18J[10]
    C_DML18J[10] = 0
    dmgsbv(_NCOMP, _LNFC, _YHP, _NCOMP, (NIV_, 0), _IFLAG, (WORK_, oWORK+1), (WORK_, oWORK+KP), (IWORK_, oIWORK+1), _INHOMO, (YHP_, oYHP+(LNFC_[oLNFC] + 1)*s1YHP+1), (WORK_, oWORK+LNFC_[oLNFC]+2), (DUM_, 0))
    LNFC_[oLNFC] = _idiv(LNFC_[oLNFC], 2)
    C_DML18J[16] = _idiv(C_DML18J[16], 2)
    C_DML18J[10] = IDP
    if not (IFLAG_[oIFLAG] != 0 or NIV_[0] != LNFC_[oLNFC]):
        for K in range(1, NCOMP + 1):
            YHP_[oYHP+K+(LNFC_[oLNFC] + 1)*s1YHP] = YHP_[oYHP+K+(C_DML18J[16] + 1)*s1YHP]
        IFLAG_[oIFLAG] = 1
    else:
        IFLAG_[oIFLAG] = 99
    return
