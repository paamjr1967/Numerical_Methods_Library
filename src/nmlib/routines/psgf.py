from .._rt import _imod

def psgf(_X, _IZ, _C, _A, _BH):
    """Subsidiary to BLKTRI"""
    PSGF = 0.0
    X = _X[0][_X[1]]
    IZ = _IZ[0][_IZ[1]]
    FSG = HSG = DD = 0.0
    J = 0
    C_, oC_ = _C
    oC = oC_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    BH_, oBH_ = _BH
    oBH = oBH_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            FSG = 1.0
            HSG = 1.0
            for J in range(1, IZ + 1):
                DD = 1.0/(X - BH_[oBH+J])
                FSG = FSG*A_[oA+J]*DD
                HSG = HSG*C_[oC+J]*DD
            _t2 = _imod(IZ, 2)
            if _t2 < 0:
                _p1 = 103
                continue
            if _t2 == 0:
                _p1 = 102
                continue
            _p1 = 103
            continue
        if _p1 == 102:
            PSGF = 1.0 - FSG - HSG
            return PSGF
        if _p1 == 103:
            PSGF = 1.0 + FSG + HSG
            return PSGF
        break
    return PSGF
