from .._rt import _scmp

def lceres(_TYPE, _UPLO, _M, _N, _AA, _AS, _LDA):
    """Test if selected elements in two arrays are equal."""
    LCERES = False
    TYPE = _TYPE[0][_TYPE[1]]
    UPLO = _UPLO[0][_UPLO[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    LDA = _LDA[0][_LDA[1]]
    I = IBEG = IEND = J = 0
    UPPER = False
    AA_, oAA_ = _AA
    s1AA = LDA
    oAA = oAA_ - s1AA - 1
    AS_, oAS_ = _AS
    s1AS = LDA
    oAS = oAS_ - s1AS - 1
    UPPER = _scmp(UPLO, 'U') == 0
    if _scmp(TYPE, 'GE') == 0:
        for J in range(1, N + 1):
            for I in range(M + 1, LDA + 1):
                if AA_[oAA+I+J*s1AA] != AS_[oAS+I+J*s1AS]:
                    LCERES = False
                    return LCERES
    elif _scmp(TYPE, 'HE') == 0:
        for J in range(1, N + 1):
            if UPPER:
                IBEG = 1
                IEND = J
            else:
                IBEG = J
                IEND = N
            for I in range(1, IBEG):
                if AA_[oAA+I+J*s1AA] != AS_[oAS+I+J*s1AS]:
                    LCERES = False
                    return LCERES
            for I in range(IEND + 1, LDA + 1):
                if AA_[oAA+I+J*s1AA] != AS_[oAS+I+J*s1AS]:
                    LCERES = False
                    return LCERES
    LCERES = True
    return LCERES
