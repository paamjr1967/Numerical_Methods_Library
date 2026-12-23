from .._rt import _common

C_CCBLK = _common('CCBLK', 7)

def bcrh(_XLL, _XRR, _IZ, _C, _A, _BH, _F, _SGN):
    """Subsidiary to CBLKTR"""
    BCRH = 0.0
    XLL = _XLL[0][_XLL[1]]
    XRR = _XRR[0][_XRR[1]]
    IZ_, oIZ = _IZ
    SGN = _SGN[0][_SGN[1]]
    X_ = [0.0]
    XL = XR = DX = 0.0
    C_, oC_ = _C
    oC = oC_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    BH_, oBH_ = _BH
    oBH = oBH_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            XL = XLL
            XR = XRR
            DX = 0.5*abs(XR - XL)
            while True:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        X_[0] = 0.5*(XL + XR)
                        _t3 = SGN*_F((X_, 0), _IZ, _C, _A, _BH)
                        if _t3 < 0:
                            _p2 = 103
                            continue
                        if _t3 == 0:
                            _p1 = 105
                            _j = 105
                            break
                        _p2 = 102
                        continue
                    if _p2 == 102:
                        XR = X_[0]
                        _p2 = 104
                        continue
                    if _p2 == 103:
                        XL = X_[0]
                        _p2 = 104
                    if _p2 == 104:
                        DX = 0.5*DX
                        _t4 = DX - C_CCBLK[3]
                        if _t4 <= 0:
                            _p1 = 105
                            _j = 105
                            break
                        _j = 101
                        break
                    break
                if _j in (101,):
                    _j = 0; continue
                if _j: break
                break
            if _j:
                _j = 0; continue
            _p1 = 105
        if _p1 == 105:
            BCRH = 0.5*(XL + XR)
            return BCRH
        break
    return BCRH
