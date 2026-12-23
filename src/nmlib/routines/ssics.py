from .._rt import _io, _pad
from .xermsg import xermsg

def ssics(_N, _NELT, _IA, _JA, _A, _ISYM, _NEL, _IEL, _JEL, _EL, _D, _R, _IWARN):
    """Incompl. Cholesky Decomposition Preconditioner SLAP Set Up. Routine to generate the Incomplete Cholesky decomposition, L*D*L-trans, of a symmetric positive definite matrix, A, which is stored in SLAP Column format.  The unit lower triangular matrix L is stored by rows, and the inverse of the diagonal matrix D is stored."""
    N = _N[0][_N[1]]
    NELT = _NELT[0][_NELT[1]]
    ISYM = _ISYM[0][_ISYM[1]]
    NEL_, oNEL = _NEL
    IWARN_, oIWARN = _IWARN
    ELTMP = 0.0
    I = IBGN = IC = ICBGN = ICEND = ICOL = IEND = IR = IRBGN = IREND = IROW = IRR = 0
    J = JBGN = JELTMP = JEND = 0
    XERN1 = '        '
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    IEL_, oIEL_ = _IEL
    oIEL = oIEL_ - 1
    JEL_, oJEL_ = _JEL
    oJEL = oJEL_ - 1
    EL_, oEL_ = _EL
    oEL = oEL_ - 1
    D_, oD_ = _D
    oD = oD_ - 1
    R_, oR_ = _R
    oR = oR_ - 1
    _j = 0
    IWARN_[oIWARN] = 0
    NEL_[oNEL] = 1
    IEL_[oIEL+1] = 1
    JEL_[oJEL+1] = 1
    EL_[oEL+1] = 1.0
    D_[oD+1] = A_[oA+1]
    for IROW in range(2, N + 1):
        NEL_[oNEL] = NEL_[oNEL] + 1
        IEL_[oIEL+IROW] = NEL_[oNEL]
        JEL_[oJEL+NEL_[oNEL]] = IROW
        EL_[oEL+NEL_[oNEL]] = 1.0
        D_[oD+IROW] = A_[oA+JA_[oJA+IROW]]
        if ISYM == 0:
            ICBGN = JA_[oJA+IROW]
            ICEND = JA_[oJA+IROW+1] - 1
        else:
            ICBGN = 1
            ICEND = IROW - 1
        for IC in range(ICBGN, ICEND + 1):
            if ISYM == 0:
                ICOL = IA_[oIA+IC]
                if ICOL >= IROW:
                    continue
            else:
                ICOL = IC
            JBGN = JA_[oJA+ICOL] + 1
            JEND = JA_[oJA+ICOL+1] - 1
            if JBGN <= JEND and IA_[oIA+JEND] >= IROW:
                for J in range(JBGN, JEND + 1):
                    if IA_[oIA+J] == IROW:
                        NEL_[oNEL] = NEL_[oNEL] + 1
                        JEL_[oJEL+NEL_[oNEL]] = ICOL
                        EL_[oEL+NEL_[oNEL]] = A_[oA+J]
                        _j = 20
                        break
                if _j:
                    _j = 0; continue
    IEL_[oIEL+N+1] = NEL_[oNEL] + 1
    for IROW in range(2, N + 1):
        IBGN = IEL_[oIEL+IROW] + 1
        IEND = IEL_[oIEL+IROW+1] - 1
        if IBGN < IEND:
            _r1 = range(IBGN, IEND)
            for I in _r1:
                for J in range(I + 1, IEND + 1):
                    if JEL_[oJEL+I] > JEL_[oJEL+J]:
                        JELTMP = JEL_[oJEL+J]
                        JEL_[oJEL+J] = JEL_[oJEL+I]
                        JEL_[oJEL+I] = JELTMP
                        ELTMP = EL_[oEL+J]
                        EL_[oEL+J] = EL_[oEL+I]
                        EL_[oEL+I] = ELTMP
            else: I = _r1.start + len(_r1)*_r1.step
    IRBGN = JA_[oJA+1] + 1
    IREND = JA_[oJA+2] - 1
    for IRR in range(IRBGN, IREND + 1):
        IR = IA_[oIA+IRR]
        I = IEL_[oIEL+IR] + 1
        EL_[oEL+I] = EL_[oEL+I]/D_[oD+1]
    for IROW in range(2, N + 1):
        _r2 = range(1, IROW)
        for I in _r2:
            R_[oR+I] = 0.0
        else: I = _r2.start + len(_r2)*_r2.step
        IBGN = IEL_[oIEL+IROW] + 1
        IEND = IEL_[oIEL+IROW+1] - 1
        if IBGN <= IEND:
            _r3 = range(IBGN, IEND + 1)
            for I in _r3:
                R_[oR+JEL_[oJEL+I]] = EL_[oEL+I]*D_[oD+JEL_[oJEL+I]]
                D_[oD+IROW] = D_[oD+IROW] - EL_[oEL+I]*R_[oR+JEL_[oJEL+I]]
            else: I = _r3.start + len(_r3)*_r3.step
            if D_[oD+IROW] <= 0.0:
                if IWARN_[oIWARN] == 0:
                    IWARN_[oIWARN] = IROW
                D_[oD+IROW] = 1.0
        IRBGN = JA_[oJA+IROW]
        IREND = JA_[oJA+IROW+1] - 1
        for IRR in range(IRBGN, IREND + 1):
            IR = IA_[oIA+IRR]
            if not IR <= IROW:
                IBGN = IEL_[oIEL+IR] + 1
                IEND = IEL_[oIEL+IR+1] - 1
                if JEL_[oJEL+IBGN] > IROW:
                    continue
                _r4 = range(IBGN, IEND + 1)
                for I in _r4:
                    if JEL_[oJEL+I] == IROW:
                        ICEND = IEND
                        while True:
                            if JEL_[oJEL+ICEND] >= IROW:
                                ICEND = ICEND - 1
                                continue
                            break
                        for IC in range(IBGN, ICEND + 1):
                            EL_[oEL+I] = EL_[oEL+I] - EL_[oEL+IC]*R_[oR+JEL_[oJEL+IC]]
                        EL_[oEL+I] = EL_[oEL+I]/D_[oD+IROW]
                        _j = 100
                        break
                else: I = _r4.start + len(_r4)*_r4.step
                if _j:
                    _j = 0; continue
                XERN1 = _pad(_io.sformat('(I8)', [IROW]), 8)
                xermsg((['SLATEC'], 0), (['SSICS'], 0), (['A and EL data structure mismatch in row ' + XERN1], 0), ([1], 0), ([2], 0))
    _r5 = range(1, N + 1)
    for I in _r5:
        D_[oD+I] = 1.0/D_[oD+I]
    else: I = _r5.start + len(_r5)*_r5.step
    return
