from .._rt import _io
from .i1mach import i1mach

ICOL = 'COL'

def dmout(_M, _N, _LDA, _A, _IFMT, _IDIGIT):
    """Subsidiary to DBOCLS and DFC"""
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    LDA = _LDA[0][_LDA[1]]
    IFMT = _IFMT[0][_IFMT[1]]
    IDIGIT = _IDIGIT[0][_IDIGIT[1]]
    LOUT = NDIGIT = K1 = K2 = I = J = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    LOUT = i1mach(([2], 0))
    _io.write(LOUT, IFMT, [])
    if M <= 0 or N <= 0 or LDA <= 0:
        return
    NDIGIT = IDIGIT
    if IDIGIT == 0:
        NDIGIT = 4
    if not IDIGIT >= 0:
        NDIGIT = -IDIGIT
        if NDIGIT > 4:
            if NDIGIT > 6:
                if NDIGIT > 14:
                    if NDIGIT > 20:
                        for K1 in range(1, N + 1):
                            K2 = K1
                            _io.write(LOUT, '10X,3(16X,A,I4,13X)', [*[_x for I_i in range(K1, K2 + 1) for _x in [ICOL, I_i]]])
                            for I in range(1, M + 1):
                                _io.write(LOUT, '1X,3HROW,I4,2X,1P,3D36.27', [I, *[_x for J_i in range(K1, K2 + 1) for _x in [A_[oA+I+J_i*s1A]]]])
                        return
                    for K1 in range(1, N + 1, 2):
                        K2 = min(N, K1 + 1)
                        _io.write(LOUT, '10X,4(12X,A,I4,9X)', [*[_x for I_i in range(K1, K2 + 1) for _x in [ICOL, I_i]]])
                        for I in range(1, M + 1):
                            _io.write(LOUT, '1X,3HROW,I4,2X,1P,4D28.19', [I, *[_x for J_i in range(K1, K2 + 1) for _x in [A_[oA+I+J_i*s1A]]]])
                    return
                for K1 in range(1, N + 1, 2):
                    K2 = min(N, K1 + 1)
                    _io.write(LOUT, '10X,5(9X,A,I4,6X)', [*[_x for I_i in range(K1, K2 + 1) for _x in [ICOL, I_i]]])
                    for I in range(1, M + 1):
                        _io.write(LOUT, '1X,3HROW,I4,2X,1P,5D22.13', [I, *[_x for J_i in range(K1, K2 + 1) for _x in [A_[oA+I+J_i*s1A]]]])
                return
            for K1 in range(1, N + 1, 4):
                K2 = min(N, K1 + 3)
                _io.write(LOUT, '10X,8(5X,A,I4,2X)', [*[_x for I_i in range(K1, K2 + 1) for _x in [ICOL, I_i]]])
                for I in range(1, M + 1):
                    _io.write(LOUT, '1X,3HROW,I4,2X,1P,8D14.5', [I, *[_x for J_i in range(K1, K2 + 1) for _x in [A_[oA+I+J_i*s1A]]]])
            return
        for K1 in range(1, N + 1, 5):
            K2 = min(N, K1 + 4)
            _io.write(LOUT, '10X,10(4X,A,I4,1X)', [*[_x for I_i in range(K1, K2 + 1) for _x in [ICOL, I_i]]])
            for I in range(1, M + 1):
                _io.write(LOUT, '1X,3HROW,I4,2X,1P,10D12.3', [I, *[_x for J_i in range(K1, K2 + 1) for _x in [A_[oA+I+J_i*s1A]]]])
        return
    if not NDIGIT > 4:
        for K1 in range(1, N + 1, 10):
            K2 = min(N, K1 + 9)
            _io.write(LOUT, '10X,8(5X,A,I4,2X)', [*[_x for I_i in range(K1, K2 + 1) for _x in [ICOL, I_i]]])
            for I in range(1, M + 1):
                _io.write(LOUT, '1X,3HROW,I4,2X,1P,10D12.3', [I, *[_x for J_i in range(K1, K2 + 1) for _x in [A_[oA+I+J_i*s1A]]]])
    if NDIGIT > 6:
        if NDIGIT > 14:
            if NDIGIT > 20:
                for K1 in range(1, N + 1, 3):
                    K2 = min(N, K1 + 2)
                    _io.write(LOUT, '10X,3(16X,A,I4,13X)', [*[_x for I_i in range(K1, K2 + 1) for _x in [ICOL, I_i]]])
                    for I in range(1, M + 1):
                        _io.write(LOUT, '1X,3HROW,I4,2X,1P,3D36.27', [I, *[_x for J_i in range(K1, K2 + 1) for _x in [A_[oA+I+J_i*s1A]]]])
                return
            for K1 in range(1, N + 1, 4):
                K2 = min(N, K1 + 3)
                _io.write(LOUT, '10X,4(12X,A,I4,9X)', [*[_x for I_i in range(K1, K2 + 1) for _x in [ICOL, I_i]]])
                for I in range(1, M + 1):
                    _io.write(LOUT, '1X,3HROW,I4,2X,1P,4D28.19', [I, *[_x for J_i in range(K1, K2 + 1) for _x in [A_[oA+I+J_i*s1A]]]])
            return
        for K1 in range(1, N + 1, 5):
            K2 = min(N, K1 + 4)
            _io.write(LOUT, '10X,5(9X,A,I4,6X)', [*[_x for I_i in range(K1, K2 + 1) for _x in [ICOL, I_i]]])
            for I in range(1, M + 1):
                _io.write(LOUT, '1X,3HROW,I4,2X,1P,5D22.13', [I, *[_x for J_i in range(K1, K2 + 1) for _x in [A_[oA+I+J_i*s1A]]]])
        return
    for K1 in range(1, N + 1, 8):
        K2 = min(N, K1 + 7)
        _io.write(LOUT, '10X,8(5X,A,I4,2X)', [*[_x for I_i in range(K1, K2 + 1) for _x in [ICOL, I_i]]])
        for I in range(1, M + 1):
            _io.write(LOUT, '1X,3HROW,I4,2X,1P,8D14.5', [I, *[_x for J_i in range(K1, K2 + 1) for _x in [A_[oA+I+J_i*s1A]]]])
    return
