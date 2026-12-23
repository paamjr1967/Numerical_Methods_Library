from .._rt import _scmp
from .cbeg import cbeg

def cmake2(_TYPE, _UPLO, _DIAG, _M, _N, _A, _NMAX, _AA, _LDA, _KL, _KU, _RESET, _TRANSL):
    """Generate values for an M by N matrix A."""
    TYPE = _TYPE[0][_TYPE[1]]
    UPLO = _UPLO[0][_UPLO[1]]
    DIAG = _DIAG[0][_DIAG[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    NMAX = _NMAX[0][_NMAX[1]]
    LDA = _LDA[0][_LDA[1]]
    KL = _KL[0][_KL[1]]
    KU = _KU[0][_KU[1]]
    RESET_, oRESET = _RESET
    TRANSL = _TRANSL[0][_TRANSL[1]]
    I = I1 = I2 = I3 = IBEG = IEND = IOFF = J = JJ = KK = 0
    GEN = LOWER = SYM = TRI = UNIT = UPPER = False
    A_, oA_ = _A
    s1A = NMAX
    oA = oA_ - s1A - 1
    AA_, oAA_ = _AA
    oAA = oAA_ - 1
    GEN = _scmp(TYPE[:1], 'G') == 0
    SYM = _scmp(TYPE[:1], 'H') == 0
    TRI = _scmp(TYPE[:1], 'T') == 0
    UPPER = (SYM or TRI) and _scmp(UPLO, 'U') == 0
    LOWER = (SYM or TRI) and _scmp(UPLO, 'L') == 0
    UNIT = TRI and _scmp(DIAG, 'U') == 0
    for J in range(1, N + 1):
        for I in range(1, M + 1):
            if GEN or UPPER and I <= J or LOWER and I >= J:
                if I <= J and J - I <= KU or I >= J and I - J <= KL:
                    A_[oA+I+J*s1A] = cbeg(_RESET) + TRANSL
                else:
                    A_[oA+I+J*s1A] = complex(0.0, 0.0)
                if I != J:
                    if SYM:
                        A_[oA+J+I*s1A] = A_[oA+I+J*s1A].conjugate()
                    elif TRI:
                        A_[oA+J+I*s1A] = complex(0.0, 0.0)
        if SYM:
            A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real, 0.0)
        if TRI:
            A_[oA+J+J*s1A] = A_[oA+J+J*s1A] + complex(1.0, 0.0)
        if UNIT:
            A_[oA+J+J*s1A] = complex(1.0, 0.0)
    if _scmp(TYPE, 'GE') == 0:
        for J in range(1, N + 1):
            for I in range(1, M + 1):
                AA_[oAA+I + (J - 1)*LDA] = A_[oA+I+J*s1A]
            for I in range(M + 1, LDA + 1):
                AA_[oAA+I + (J - 1)*LDA] = complex(-10000000000.0, 10000000000.0)
    elif _scmp(TYPE, 'GB') == 0:
        for J in range(1, N + 1):
            _r1 = range(1, KU + 1 - J + 1)
            for I1 in _r1:
                AA_[oAA+I1 + (J - 1)*LDA] = complex(-10000000000.0, 10000000000.0)
            else: I1 = _r1.start + len(_r1)*_r1.step
            _r2 = range(I1, min(KL + KU + 1, KU + 1 + M - J) + 1)
            for I2 in _r2:
                AA_[oAA+I2 + (J - 1)*LDA] = A_[oA+I2 + J - KU+J*s1A-1]
            else: I2 = _r2.start + len(_r2)*_r2.step
            for I3 in range(I2, LDA + 1):
                AA_[oAA+I3 + (J - 1)*LDA] = complex(-10000000000.0, 10000000000.0)
    elif _scmp(TYPE, 'HE') == 0 or _scmp(TYPE, 'TR') == 0:
        for J in range(1, N + 1):
            if UPPER:
                IBEG = 1
                if UNIT:
                    IEND = J - 1
                else:
                    IEND = J
            else:
                if UNIT:
                    IBEG = J + 1
                else:
                    IBEG = J
                IEND = N
            for I in range(1, IBEG):
                AA_[oAA+I + (J - 1)*LDA] = complex(-10000000000.0, 10000000000.0)
            for I in range(IBEG, IEND + 1):
                AA_[oAA+I + (J - 1)*LDA] = A_[oA+I+J*s1A]
            for I in range(IEND + 1, LDA + 1):
                AA_[oAA+I + (J - 1)*LDA] = complex(-10000000000.0, 10000000000.0)
            if SYM:
                JJ = J + (J - 1)*LDA
                AA_[oAA+JJ] = complex(AA_[oAA+JJ].real, -10000000000.0)
    elif _scmp(TYPE, 'HB') == 0 or _scmp(TYPE, 'TB') == 0:
        for J in range(1, N + 1):
            if UPPER:
                KK = KL + 1
                IBEG = max(1, KL + 2 - J)
                if UNIT:
                    IEND = KL
                else:
                    IEND = KL + 1
            else:
                KK = 1
                if UNIT:
                    IBEG = 2
                else:
                    IBEG = 1
                IEND = min(KL + 1, 1 + M - J)
            for I in range(1, IBEG):
                AA_[oAA+I + (J - 1)*LDA] = complex(-10000000000.0, 10000000000.0)
            for I in range(IBEG, IEND + 1):
                AA_[oAA+I + (J - 1)*LDA] = A_[oA+I + J - KK+J*s1A]
            for I in range(IEND + 1, LDA + 1):
                AA_[oAA+I + (J - 1)*LDA] = complex(-10000000000.0, 10000000000.0)
            if SYM:
                JJ = KK + (J - 1)*LDA
                AA_[oAA+JJ] = complex(AA_[oAA+JJ].real, -10000000000.0)
    elif _scmp(TYPE, 'HP') == 0 or _scmp(TYPE, 'TP') == 0:
        IOFF = 0
        for J in range(1, N + 1):
            if UPPER:
                IBEG = 1
                IEND = J
            else:
                IBEG = J
                IEND = N
            for I in range(IBEG, IEND + 1):
                IOFF = IOFF + 1
                AA_[oAA+IOFF] = A_[oA+I+J*s1A]
                if I == J:
                    if UNIT:
                        AA_[oAA+IOFF] = complex(-10000000000.0, 10000000000.0)
                    if SYM:
                        AA_[oAA+IOFF] = complex(AA_[oAA+IOFF].real, -10000000000.0)
    return
