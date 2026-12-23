from .._rt import _io
from .i1mach import i1mach

def svout(_N, _SX, _IFMT, _IDIGIT):
    """Subsidiary to SPLP"""
    N = _N[0][_N[1]]
    IFMT = _IFMT[0][_IFMT[1]]
    IDIGIT = _IDIGIT[0][_IDIGIT[1]]
    J = LOUT = NDIGIT = K1 = K2 = I = 0
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    J = 2
    LOUT = i1mach(([J], 0))
    _io.write(LOUT, IFMT, [])
    if N <= 0:
        return
    NDIGIT = IDIGIT
    if IDIGIT == 0:
        NDIGIT = 4
    if IDIGIT >= 0:
        if NDIGIT > 4:
            if NDIGIT > 6:
                if NDIGIT > 10:
                    for K1 in range(1, N + 1, 5):
                        K2 = min(N, K1 + 4)
                        _io.write(LOUT, "1X,I4,' - ',I4,1X,1P,5E24.13", [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [SX_[oSX+I_i]]]])
                    return
                for K1 in range(1, N + 1, 6):
                    K2 = min(N, K1 + 5)
                    _io.write(LOUT, "1X,I4,' - ',I4,1X,1P,6E18.9", [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [SX_[oSX+I_i]]]])
                return
            for K1 in range(1, N + 1, 8):
                K2 = min(N, K1 + 7)
                _io.write(LOUT, "1X,I4,' - ',I4,1X,1P,8E14.5", [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [SX_[oSX+I_i]]]])
            return
        for K1 in range(1, N + 1, 10):
            K2 = min(N, K1 + 9)
            _io.write(LOUT, "1X,I4,' - ',I4,1P,10E12.3", [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [SX_[oSX+I_i]]]])
        return
    NDIGIT = -IDIGIT
    if NDIGIT > 4:
        if NDIGIT > 6:
            if NDIGIT > 10:
                for K1 in range(1, N + 1, 2):
                    K2 = min(N, K1 + 1)
                    _io.write(LOUT, "1X,I4,' - ',I4,1X,1P,5E24.13", [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [SX_[oSX+I_i]]]])
                return
            for K1 in range(1, N + 1, 3):
                K2 = min(N, K1 + 2)
                _io.write(LOUT, "1X,I4,' - ',I4,1X,1P,6E18.9", [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [SX_[oSX+I_i]]]])
            return
        for K1 in range(1, N + 1, 4):
            K2 = min(N, K1 + 3)
            _io.write(LOUT, "1X,I4,' - ',I4,1X,1P,8E14.5", [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [SX_[oSX+I_i]]]])
        return
    for K1 in range(1, N + 1, 5):
        K2 = min(N, K1 + 4)
        _io.write(LOUT, "1X,I4,' - ',I4,1P,10E12.3", [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [SX_[oSX+I_i]]]])
    return
