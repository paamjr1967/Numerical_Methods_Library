from .._rt import _common, _io
from .r1mach import r1mach
from .snrm2 import snrm2

C_SSLBLK = _common('SSLBLK', 1)

def isscgs(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MATVEC, _MSOLVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _R0, _P, _Q, _U, _V1, _V2, _RWORK, _IWORK, _AK, _BK, _BNRM, _SOLNRM):
    """Preconditioned BiConjugate Gradient Squared Stop Test. This routine calculates the stop test for the BiConjugate Gradient Squared iteration scheme.  It returns a non-zero if the error estimate (the type of which is determined by ITOL) is less than the user specified tolerance TOL."""
    ISSCGS = 0
    N_, oN = _N
    NELT_, oNELT = _NELT
    ISYM_, oISYM = _ISYM
    ITOL = _ITOL[0][_ITOL[1]]
    TOL = _TOL[0][_TOL[1]]
    ITMAX = _ITMAX[0][_ITMAX[1]]
    ITER = _ITER[0][_ITER[1]]
    ERR_, oERR = _ERR
    IERR_, oIERR = _IERR
    IUNIT = _IUNIT[0][_IUNIT[1]]
    AK = _AK[0][_AK[1]]
    BK = _BK[0][_BK[1]]
    BNRM_, oBNRM = _BNRM
    SOLNRM_, oSOLNRM = _SOLNRM
    I = 0
    B_, oB_ = _B
    oB = oB_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    R_, oR_ = _R
    oR = oR_ - 1
    R0_, oR0_ = _R0
    oR0 = oR0_ - 1
    P_, oP_ = _P
    oP = oP_ - 1
    Q_, oQ_ = _Q
    oQ = oQ_ - 1
    U_, oU_ = _U
    oU = oU_ - 1
    V1_, oV1_ = _V1
    oV1 = oV1_ - 1
    V2_, oV2_ = _V2
    oV2 = oV2_ - 1
    RWORK_, oRWORK_ = _RWORK
    oRWORK = oRWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    ISSCGS = 0
    if ITOL == 1:
        if ITER == 0:
            BNRM_[oBNRM] = snrm2(_N, _B, ([1], 0))
        _MATVEC(_N, _X, _V2, _NELT, _IA, _JA, _A, _ISYM)
        for I in range(1, N_[oN] + 1):
            V2_[oV2+I] = V2_[oV2+I] - B_[oB+I]
        ERR_[oERR] = snrm2(_N, _V2, ([1], 0))/BNRM_[oBNRM]
    elif ITOL == 2:
        if ITER == 0:
            _MSOLVE(_N, _B, _V2, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
            BNRM_[oBNRM] = snrm2(_N, _V2, ([1], 0))
        ERR_[oERR] = snrm2(_N, _R, ([1], 0))/BNRM_[oBNRM]
    elif ITOL == 11:
        if ITER == 0:
            SOLNRM_[oSOLNRM] = snrm2(_N, (C_SSLBLK, 0), ([1], 0))
        for I in range(1, N_[oN] + 1):
            V2_[oV2+I] = X_[oX+I] - C_SSLBLK[I-1]
        ERR_[oERR] = snrm2(_N, _V2, ([1], 0))/SOLNRM_[oSOLNRM]
    else:
        ERR_[oERR] = r1mach(([2], 0))
        IERR_[oIERR] = 3
    if IUNIT != 0:
        if ITER == 0:
            _io.write(IUNIT, "' Preconditioned BiConjugate Gradient Squared for ',            'N, ITOL = ',I5, I5,                                              /' ITER','   Error Estimate','            Alpha',                 '             Beta'", [N_[oN], ITOL])
            _io.write(IUNIT, '1X,I4,1X,E16.7,1X,E16.7,1X,E16.7', [ITER, ERR_[oERR]])
        else:
            _io.write(IUNIT, '1X,I4,1X,E16.7,1X,E16.7,1X,E16.7', [ITER, ERR_[oERR], AK, BK])
    if ERR_[oERR] <= TOL:
        ISSCGS = 1
    return ISSCGS
