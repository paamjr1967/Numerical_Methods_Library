from .._rt import _io
from .i1mach import i1mach

def dvout(_N, _DX, _IFMT, _IDIGIT):
    """Subsidiary to DSPLP"""
    N = _N[0][_N[1]]
    IFMT = _IFMT[0][_IFMT[1]]
    IDIGIT = _IDIGIT[0][_IDIGIT[1]]
    LOUT = NDIGIT = K1 = K2 = I = 0
    DX_, oDX_ = _DX
    oDX = oDX_ - 1
    LOUT = i1mach(([2], 0))
    _io.write(LOUT, IFMT, [])
    if N <= 0:
        return
    NDIGIT = IDIGIT
    if IDIGIT == 0:
        NDIGIT = 6
    if IDIGIT >= 0:
        if NDIGIT > 6:
            if NDIGIT > 14:
                if NDIGIT > 20:
                    for K1 in range(1, N + 1, 3):
                        K2 = min(N, K1 + 2)
                        _io.write(LOUT, '1X,I4,3H - ,I4,1X,1P,3D36.27', [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [DX_[oDX+I_i]]]])
                    return
                for K1 in range(1, N + 1, 4):
                    K2 = min(N, K1 + 3)
                    _io.write(LOUT, '1X,I4,3H - ,I4,1X,1P,4D28.19', [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [DX_[oDX+I_i]]]])
                return
            for K1 in range(1, N + 1, 5):
                K2 = min(N, K1 + 4)
                _io.write(LOUT, '1X,I4,3H - ,I4,1X,1P,5D22.13', [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [DX_[oDX+I_i]]]])
            return
        for K1 in range(1, N + 1, 8):
            K2 = min(N, K1 + 7)
            _io.write(LOUT, '1X,I4,3H - ,I4,1X,1P,8D14.5', [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [DX_[oDX+I_i]]]])
        return
    NDIGIT = -IDIGIT
    if NDIGIT > 6:
        if NDIGIT > 14:
            if NDIGIT > 20:
                for K1 in range(1, N + 1):
                    K2 = K1
                    _io.write(LOUT, '1X,I4,3H - ,I4,1X,1P,3D36.27', [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [DX_[oDX+I_i]]]])
                return
            for K1 in range(1, N + 1, 2):
                K2 = min(N, K1 + 1)
                _io.write(LOUT, '1X,I4,3H - ,I4,1X,1P,4D28.19', [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [DX_[oDX+I_i]]]])
            return
        for K1 in range(1, N + 1, 2):
            K2 = min(N, K1 + 1)
            _io.write(LOUT, '1X,I4,3H - ,I4,1X,1P,5D22.13', [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [DX_[oDX+I_i]]]])
        return
    for K1 in range(1, N + 1, 4):
        K2 = min(N, K1 + 3)
        _io.write(LOUT, '1X,I4,3H - ,I4,1X,1P,8D14.5', [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [DX_[oDX+I_i]]]])
    return
