from .._rt import _idiv, _scmp
from .cbeg import cbeg

def cmake3(_TYPE, _UPLO, _DIAG, _M, _N, _A, _NMAX, _AA, _LDA, _RESET, _TRANSL):
    """Generate values for an M by N matrix A."""
    TYPE = _TYPE[0][_TYPE[1]]
    UPLO = _UPLO[0][_UPLO[1]]
    DIAG = _DIAG[0][_DIAG[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    NMAX = _NMAX[0][_NMAX[1]]
    LDA = _LDA[0][_LDA[1]]
    RESET_, oRESET = _RESET
    TRANSL = _TRANSL[0][_TRANSL[1]]
    I = IBEG = IEND = J = JJ = 0
    GEN = LOWER = SYM = TRI = UNIT = UPPER = HER = False
    A_, oA_ = _A
    s1A = NMAX
    oA = oA_ - s1A - 1
    AA_, oAA_ = _AA
    oAA = oAA_ - 1
    GEN = _scmp(TYPE, 'GE') == 0
    HER = _scmp(TYPE, 'HE') == 0
    SYM = _scmp(TYPE, 'SY') == 0
    TRI = _scmp(TYPE, 'TR') == 0
    UPPER = (HER or SYM or TRI) and _scmp(UPLO, 'U') == 0
    LOWER = (HER or SYM or TRI) and _scmp(UPLO, 'L') == 0
    UNIT = TRI and _scmp(DIAG, 'U') == 0
    for J in range(1, N + 1):
        for I in range(1, M + 1):
            if GEN or UPPER and I <= J or LOWER and I >= J:
                A_[oA+I+J*s1A] = cbeg(_RESET) + TRANSL
                if I != J:
                    if N > 3 and J == _idiv(N, 2):
                        A_[oA+I+J*s1A] = complex(0.0, 0.0)
                    if HER:
                        A_[oA+J+I*s1A] = A_[oA+I+J*s1A].conjugate()
                    elif SYM:
                        A_[oA+J+I*s1A] = A_[oA+I+J*s1A]
                    elif TRI:
                        A_[oA+J+I*s1A] = complex(0.0, 0.0)
        if HER:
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
    elif _scmp(TYPE, 'HE') == 0 or _scmp(TYPE, 'SY') == 0 or _scmp(TYPE, 'TR') == 0:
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
            if HER:
                JJ = J + (J - 1)*LDA
                AA_[oAA+JJ] = complex(AA_[oAA+JJ].real, -10000000000.0)
    return
