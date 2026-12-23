def cpbdi(_ABD, _LDA, _N, _M, _DET):
    """Compute the determinant of a complex Hermitian positive definite band matrix using the factors computed by CPBCO or CPBFA."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    S = 0.0
    I = 0
    ABD_, oABD_ = _ABD
    s1ABD = LDA
    oABD = oABD_ - s1ABD - 1
    DET_, oDET_ = _DET
    oDET = oDET_ - 1
    DET_[oDET+1] = 1.0
    DET_[oDET+2] = 0.0
    S = 10.0
    for I in range(1, N + 1):
        DET_[oDET+1] = ABD_[oABD+M+I*s1ABD+1].real**2*DET_[oDET+1]
        if DET_[oDET+1] == 0.0:
            return
        while True:
            if not DET_[oDET+1] >= 1.0:
                DET_[oDET+1] = S*DET_[oDET+1]
                DET_[oDET+2] = DET_[oDET+2] - 1.0
                continue
            break
        while True:
            if not DET_[oDET+1] < S:
                DET_[oDET+1] = DET_[oDET+1]/S
                DET_[oDET+2] = DET_[oDET+2] + 1.0
                continue
            break
    return
