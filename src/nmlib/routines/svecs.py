from .._rt import _common, _idiv
from .mgsbv import mgsbv

C_ML18JR = _common('ML18JR', 18)

def svecs(_NCOMP, _LNFC, _YHP, _WORK, _IWORK, _INHOMO, _IFLAG):
    """Subsidiary to BVSUP"""
    NCOMP = _NCOMP[0][_NCOMP[1]]
    LNFC_, oLNFC = _LNFC
    INHOMO = _INHOMO[0][_INHOMO[1]]
    IFLAG_, oIFLAG = _IFLAG
    NIV_ = [0]
    DUM_ = [0.0]
    KP = IDP = K = 0
    YHP_, oYHP_ = _YHP
    s1YHP = NCOMP
    oYHP = oYHP_ - s1YHP - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            if LNFC_[oLNFC] != 1:
                NIV_[0] = LNFC_[oLNFC]
                LNFC_[oLNFC] = 2*LNFC_[oLNFC]
                C_ML18JR[16] = 2*C_ML18JR[16]
                KP = LNFC_[oLNFC] + 2 + C_ML18JR[16]
                IDP = C_ML18JR[10]
                C_ML18JR[10] = 0
                mgsbv(_NCOMP, _LNFC, _YHP, _NCOMP, (NIV_, 0), _IFLAG, (WORK_, oWORK+1), (WORK_, oWORK+KP), (IWORK_, oIWORK+1), _INHOMO, (YHP_, oYHP+(LNFC_[oLNFC] + 1)*s1YHP+1), (WORK_, oWORK+LNFC_[oLNFC]+2), (DUM_, 0))
                LNFC_[oLNFC] = _idiv(LNFC_[oLNFC], 2)
                C_ML18JR[16] = _idiv(C_ML18JR[16], 2)
                C_ML18JR[10] = IDP
                if IFLAG_[oIFLAG] == 0 and NIV_[0] == LNFC_[oLNFC]:
                    _p1 = 5
                    continue
                IFLAG_[oIFLAG] = 99
                return
            _p1 = 5
        if _p1 == 5:
            for K in range(1, NCOMP + 1):
                YHP_[oYHP+K+(LNFC_[oLNFC] + 1)*s1YHP] = YHP_[oYHP+K+(C_ML18JR[16] + 1)*s1YHP]
            IFLAG_[oIFLAG] = 1
            return
        break
