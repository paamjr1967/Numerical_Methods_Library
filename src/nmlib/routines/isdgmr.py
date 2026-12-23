from .._rt import _common, _io, sqrt
from .d1mach import d1mach
from .dcopy import dcopy
from .dnrm2 import dnrm2
from .drlcal import drlcal
from .dscal import dscal
from .dxlcal import dxlcal

C_DSLBLK = _common('DSLBLK', 1)
SOLNRM_ = [0.0]

def isdgmr(_N, _B, _X, _XL, _NELT, _IA, _JA, _A, _ISYM, _MSOLVE, _NMSL, _ITOL, _TOL, _ITMAX, _ITER, _ERR, _IUNIT, _R, _Z, _DZ, _RWORK, _IWORK, _RNRM, _BNRM, _SB, _SX, _JSCAL, _KMP, _LGMR, _MAXL, _MAXLP1, _V, _Q, _SNORMW, _PROD, _R0NRM, _HES, _JPRE):
    """Generalized Minimum Residual Stop Test. This routine calculates the stop test for the Generalized Minimum RESidual (GMRES) iteration scheme.  It returns a non-zero if the error estimate (the type of which is determined by ITOL) is less than the user specified tolerance TOL."""
    ISDGMR = 0
    N_, oN = _N
    NELT_, oNELT = _NELT
    ISYM_, oISYM = _ISYM
    NMSL_, oNMSL = _NMSL
    ITOL = _ITOL[0][_ITOL[1]]
    TOL = _TOL[0][_TOL[1]]
    ITMAX = _ITMAX[0][_ITMAX[1]]
    ITER = _ITER[0][_ITER[1]]
    ERR_, oERR = _ERR
    IUNIT = _IUNIT[0][_IUNIT[1]]
    RNRM = _RNRM[0][_RNRM[1]]
    BNRM = _BNRM[0][_BNRM[1]]
    JSCAL = _JSCAL[0][_JSCAL[1]]
    KMP = _KMP[0][_KMP[1]]
    LGMR = _LGMR[0][_LGMR[1]]
    MAXL = _MAXL[0][_MAXL[1]]
    MAXLP1 = _MAXLP1[0][_MAXLP1[1]]
    SNORMW = _SNORMW[0][_SNORMW[1]]
    PROD = _PROD[0][_PROD[1]]
    R0NRM = _R0NRM[0][_R0NRM[1]]
    JPRE = _JPRE[0][_JPRE[1]]
    DXNRM = FUZZ = RAT = RATMAX = TEM = 0.0
    I = IELMAX = 0
    B_, oB_ = _B
    oB = oB_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    XL_, oXL_ = _XL
    oXL = oXL_ - 1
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
    DZ_, oDZ_ = _DZ
    oDZ = oDZ_ - 1
    RWORK_, oRWORK_ = _RWORK
    oRWORK = oRWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    SB_, oSB_ = _SB
    oSB = oSB_ - 1
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    V_, oV_ = _V
    s1V = N_[oN]
    oV = oV_ - s1V - 1
    Q_, oQ_ = _Q
    oQ = oQ_ - 1
    HES_, oHES_ = _HES
    s1HES = MAXLP1
    oHES = oHES_ - s1HES - 1
    ISDGMR = 0
    if ITOL == 0:
        ERR_[oERR] = RNRM/BNRM
    if ITOL > 0 and ITOL <= 3:
        if LGMR != 0:
            drlcal(_N, _KMP, _LGMR, _MAXL, _V, _Q, _R, _SNORMW, _PROD, _R0NRM)
        if ITOL <= 2:
            ERR_[oERR] = dnrm2(_N, _R, ([1], 0))/BNRM
            if KMP < MAXL and LGMR != 0:
                TEM = 1.0/(R0NRM*PROD)
                dscal(_N, ([TEM], 0), _R, ([1], 0))
        elif ITOL == 3:
            if JPRE > 0:
                _MSOLVE(_N, _R, _DZ, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK)
                NMSL_[oNMSL] = NMSL_[oNMSL] + 1
            if KMP < MAXL and LGMR != 0:
                TEM = 1.0/(R0NRM*PROD)
                dscal(_N, ([TEM], 0), _R, ([1], 0))
            FUZZ = d1mach(([1], 0))
            IELMAX = 1
            RATMAX = abs(DZ_[oDZ+1])/max(abs(X_[oX+1]), FUZZ)
            for I in range(2, N_[oN] + 1):
                RAT = abs(DZ_[oDZ+I])/max(abs(X_[oX+I]), FUZZ)
                if RAT > RATMAX:
                    IELMAX = I
                    RATMAX = RAT
            ERR_[oERR] = RATMAX
            if RATMAX <= TOL:
                ISDGMR = 1
            if IUNIT > 0:
                _io.write(IUNIT, "1X,' ITER = ',I5, ' IELMAX = ',I5,                              ' |R(IELMAX)/X(IELMAX)| = ',D12.5", [ITER, IELMAX, RATMAX])
            return ISDGMR
    if ITOL == 11:
        if LGMR != 0 and ITER > 0:
            dxlcal(_N, _LGMR, _X, _XL, _XL, _HES, _MAXLP1, _Q, _V, _R0NRM, _DZ, _SX, _JSCAL, _JPRE, _MSOLVE, _NMSL, _RWORK, _IWORK, _NELT, _IA, _JA, _A, _ISYM)
        elif ITER == 0:
            dcopy(_N, _X, ([1], 0), _XL, ([1], 0))
        else:
            return ISDGMR
        if JSCAL == 0 or JSCAL == 2:
            if ITER == 0:
                SOLNRM_[0] = dnrm2(_N, (C_DSLBLK, 0), ([1], 0))
            for I in range(1, N_[oN] + 1):
                DZ_[oDZ+I] = XL_[oXL+I] - C_DSLBLK[I-1]
            ERR_[oERR] = dnrm2(_N, _DZ, ([1], 0))/SOLNRM_[0]
        else:
            if ITER == 0:
                SOLNRM_[0] = 0.0
                for I in range(1, N_[oN] + 1):
                    SOLNRM_[0] = SOLNRM_[0] + (SX_[oSX+I]*C_DSLBLK[I-1])**2
                SOLNRM_[0] = sqrt(SOLNRM_[0])
            DXNRM = 0.0
            for I in range(1, N_[oN] + 1):
                DXNRM = DXNRM + (SX_[oSX+I]*(XL_[oXL+I] - C_DSLBLK[I-1]))**2
            DXNRM = sqrt(DXNRM)
            ERR_[oERR] = DXNRM/SOLNRM_[0]
    if IUNIT != 0:
        if ITER == 0:
            _io.write(IUNIT, "' Generalized Minimum Residual(',I3,I3,') for ',                'N, ITOL = ',I5, I5,                                              /' ITER','   Natural Err Est','   Error Estimate'", [N_[oN], ITOL, MAXL, KMP])
        _io.write(IUNIT, '1X,I4,1X,D16.7,1X,D16.7', [ITER, RNRM/BNRM, ERR_[oERR]])
    if ERR_[oERR] <= TOL:
        ISDGMR = 1
    return ISDGMR
