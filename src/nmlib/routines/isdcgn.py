from .._rt import _common, _io
from .d1mach import d1mach
from .dnrm2 import dnrm2

C_DSLBLK = _common('DSLBLK', 1)

def isdcgn(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _MATVEC, _MTTVEC, _MSOLVE, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IERR, _IUNIT, _R, _Z, _P, _ATP, _ATZ, _DZ, _ATDZ, _RWORK, _IWORK, _AK, _BK, _BNRM, _SOLNRM):
    """Preconditioned CG on Normal Equations Stop Test. This routine calculates the stop test for the Conjugate Gradient iteration scheme applied to the normal equations. It returns a non-zero if the error estimate (the type of which is determined by ITOL) is less than the user specified tolerance TOL."""
    ISDCGN = 0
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
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    P_, oP_ = _P
    oP = oP_ - 1
    ATP_, oATP_ = _ATP
    oATP = oATP_ - 1
    ATZ_, oATZ_ = _ATZ
    oATZ = oATZ_ - 1
    DZ_, oDZ_ = _DZ
    oDZ = oDZ_ - 1
    ATDZ_, oATDZ_ = _ATDZ
    oATDZ = oATDZ_ - 1
    RWORK_, oRWORK_ = _RWORK
    oRWORK = oRWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    ISDCGN = 0
    if ITOL == 1:
        if ITER == 0:
            BNRM_[oBNRM] = dnrm2(_N, _B, ([1], 0))
        ERR_[oERR] = dnrm2(_N, _R, ([1], 0))/BNRM_[oBNRM]
    elif ITOL == 2:
        if ITER == 0:
            _MSOLVE(_N, _B, _DZ, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
            _MTTVEC(_N, _DZ, _ATDZ, _NELT, _IA, _JA, _A, _ISYM)
            BNRM_[oBNRM] = dnrm2(_N, _ATDZ, ([1], 0))
        ERR_[oERR] = dnrm2(_N, _ATZ, ([1], 0))/BNRM_[oBNRM]
    elif ITOL == 11:
        if ITER == 0:
            SOLNRM_[oSOLNRM] = dnrm2(_N, (C_DSLBLK, 0), ([1], 0))
        for I in range(1, N_[oN] + 1):
            DZ_[oDZ+I] = X_[oX+I] - C_DSLBLK[I-1]
        ERR_[oERR] = dnrm2(_N, _DZ, ([1], 0))/SOLNRM_[oSOLNRM]
    else:
        ERR_[oERR] = d1mach(([2], 0))
        IERR_[oIERR] = 3
    if IUNIT != 0:
        if ITER == 0:
            _io.write(IUNIT, "' PCG Applied to the Normal Equations for ',                    'N, ITOL = ',I5, I5,                                              /' ITER','   Error Estimate','            Alpha',                 '             Beta'", [N_[oN], ITOL])
            _io.write(IUNIT, '1X,I4,1X,D16.7,1X,D16.7,1X,D16.7', [ITER, ERR_[oERR]])
        else:
            _io.write(IUNIT, '1X,I4,1X,D16.7,1X,D16.7,1X,D16.7', [ITER, ERR_[oERR], AK, BK])
    if ERR_[oERR] <= TOL:
        ISDCGN = 1
    return ISDCGN
