from .._rt import cos, cosh, sin, sinh

def zshch(_ZR, _ZI, _CSHR, _CSHI, _CCHR, _CCHI):
    """Subsidiary to ZBESH and ZBESK"""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    CSHR_, oCSHR = _CSHR
    CSHI_, oCSHI = _CSHI
    CCHR_, oCCHR = _CCHR
    CCHI_, oCCHI = _CCHI
    CH = CN = SH = SN = 0.0
    SH = sinh(ZR)
    CH = cosh(ZR)
    SN = sin(ZI)
    CN = cos(ZI)
    CSHR_[oCSHR] = SH*CN
    CSHI_[oCSHI] = CH*SN
    CCHR_[oCCHR] = CH*CN
    CCHI_[oCCHI] = SH*SN
    return
