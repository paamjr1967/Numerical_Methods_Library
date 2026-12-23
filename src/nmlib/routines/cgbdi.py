def cgbdi(_ABD, _LDA, _N, _ML, _MU, _IPVT, _DET):
    """Compute the determinant of a complex band matrix using the factors from CGBCO or CGBFA."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    ML = _ML[0][_ML[1]]
    MU = _MU[0][_MU[1]]
    TEN = 0.0
    I = M = 0
    ZDUM = complex(0.0, 0.0)
    ABD_, oABD_ = _ABD
    s1ABD = LDA
    oABD = oABD_ - s1ABD - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    DET_, oDET_ = _DET
    oDET = oDET_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    M = ML + MU + 1
    DET_[oDET+1] = complex(1.0, 0.0)
    DET_[oDET+2] = complex(0.0, 0.0)
    TEN = 10.0
    for I in range(1, N + 1):
        if IPVT_[oIPVT+I] != I:
            DET_[oDET+1] = -DET_[oDET+1]
        DET_[oDET+1] = ABD_[oABD+M+I*s1ABD]*DET_[oDET+1]
        if CABS1(DET_[oDET+1]) == 0.0:
            return
        while True:
            if not CABS1(DET_[oDET+1]) >= 1.0:
                DET_[oDET+1] = complex(TEN, 0.0)*DET_[oDET+1]
                DET_[oDET+2] = DET_[oDET+2] - complex(1.0, 0.0)
                continue
            break
        while True:
            if not CABS1(DET_[oDET+1]) < TEN:
                DET_[oDET+1] = DET_[oDET+1]/complex(TEN, 0.0)
                DET_[oDET+2] = DET_[oDET+2] + complex(1.0, 0.0)
                continue
            break
    return
