from .._rt import cos, cosh, sin, sinh

def cshch(_Z, _CSH, _CCH):
    """Subsidiary to CBESH and CBESK"""
    Z = _Z[0][_Z[1]]
    CSH_, oCSH = _CSH
    CCH_, oCCH = _CCH
    CCHI = CCHR = CH = CN = CSHI = CSHR = SH = SN = X = Y = 0.0
    X = Z.real
    Y = Z.imag
    SH = sinh(X)
    CH = cosh(X)
    SN = sin(Y)
    CN = cos(Y)
    CSHR = SH*CN
    CSHI = CH*SN
    CSH_[oCSH] = complex(CSHR, CSHI)
    CCHR = CH*CN
    CCHI = SH*SN
    CCH_[oCCH] = complex(CCHR, CCHI)
    return
