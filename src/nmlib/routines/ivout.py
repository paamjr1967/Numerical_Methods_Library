from .._rt import _io
from .i1mach import i1mach

def ivout(_N, _IX, _IFMT, _IDIGIT):
    """Subsidiary to SPLP"""
    N = _N[0][_N[1]]
    IFMT = _IFMT[0][_IFMT[1]]
    IDIGIT = _IDIGIT[0][_IDIGIT[1]]
    J = LOUT = NDIGIT = K1 = K2 = I = 0
    IX_, oIX_ = _IX
    oIX = oIX_ - 1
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
                    for K1 in range(1, N + 1, 7):
                        K2 = min(N, K1 + 6)
                        _io.write(LOUT, "1X,I4,' - ',I4,7(1X,I15)", [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [IX_[oIX+I_i]]]])
                    return
                for K1 in range(1, N + 1, 10):
                    K2 = min(N, K1 + 9)
                    _io.write(LOUT, "1X,I4,' - ',I4,10(1X,I11)", [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [IX_[oIX+I_i]]]])
                return
            for K1 in range(1, N + 1, 15):
                K2 = min(N, K1 + 14)
                _io.write(LOUT, "1X,I4,' - ',I4,15(1X,I7)", [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [IX_[oIX+I_i]]]])
            return
        for K1 in range(1, N + 1, 20):
            K2 = min(N, K1 + 19)
            _io.write(LOUT, "1X,I4,' - ',I4,20(1X,I5)", [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [IX_[oIX+I_i]]]])
        return
    NDIGIT = -IDIGIT
    if NDIGIT > 4:
        if NDIGIT > 6:
            if NDIGIT > 10:
                for K1 in range(1, N + 1, 3):
                    K2 = min(N, K1 + 2)
                    _io.write(LOUT, "1X,I4,' - ',I4,7(1X,I15)", [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [IX_[oIX+I_i]]]])
                return
            for K1 in range(1, N + 1, 5):
                K2 = min(N, K1 + 4)
                _io.write(LOUT, "1X,I4,' - ',I4,10(1X,I11)", [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [IX_[oIX+I_i]]]])
            return
        for K1 in range(1, N + 1, 7):
            K2 = min(N, K1 + 6)
            _io.write(LOUT, "1X,I4,' - ',I4,15(1X,I7)", [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [IX_[oIX+I_i]]]])
        return
    for K1 in range(1, N + 1, 10):
        K2 = min(N, K1 + 9)
        _io.write(LOUT, "1X,I4,' - ',I4,20(1X,I5)", [K1, K2, *[_x for I_i in range(K1, K2 + 1) for _x in [IX_[oIX+I_i]]]])
    return
