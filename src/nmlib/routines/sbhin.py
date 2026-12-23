from .._rt import _imod, _io, _pad, _scmp

def sbhin(_N, _NELT, _IA, _JA, _A, _ISYM, _SOLN, _RHS, _IUNIT, _JOB):
    """Read a Sparse Linear System in the Boeing/Harwell Format. The matrix is read in and if the right hand side is also present in the input file then it too is read in.  The matrix is then modified to be in the SLAP Column format."""
    N_, oN = _N
    NELT_, oNELT = _NELT
    ISYM_, oISYM = _ISYM
    IUNIT = _IUNIT[0][_IUNIT[1]]
    JOB_, oJOB = _JOB
    TEMP = 0.0
    I = IBGN = ICOL = IEND = ITEMP = J = JOBRET = NIND = NNVLS = NRHSLS = NROW = 0
    CODE = '   '
    PNTFMT = RINFMT = '                '
    NVLFMT = RHSFMT = '                    '
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    SOLN_, oSOLN_ = _SOLN
    oSOLN = oSOLN_ - 1
    RHS_, oRHS_ = _RHS
    oRHS = oRHS_ - 1
    _j = 0
    _rd1 = _io.read(IUNIT, 'A80')
    TITLE = _pad(_rd1.next('S'), 80)
    _rd2 = _io.read(IUNIT, '5I14')
    NLINE = _rd2.next('I')
    NPLS = _rd2.next('I')
    NRILS = _rd2.next('I')
    NNVLS = _rd2.next('I')
    NRHSLS = _rd2.next('I')
    _rd3 = _io.read(IUNIT, 'A3, 11X, 4I14')
    CODE = _pad(_rd3.next('S'), 3)
    NROW = _rd3.next('I')
    NCOL = _rd3.next('I')
    NIND = _rd3.next('I')
    NELE = _rd3.next('I')
    _rd4 = _io.read(IUNIT, '2A16, 2A20')
    PNTFMT = _pad(_rd4.next('S'), 16)
    RINFMT = _pad(_rd4.next('S'), 16)
    NVLFMT = _pad(_rd4.next('S'), 20)
    RHSFMT = _pad(_rd4.next('S'), 20)
    if NROW > N_[oN]:
        N_[oN] = NROW
        JOBRET = -1
        JOB_[oJOB] = JOBRET
        return
    if NIND > NELT_[oNELT]:
        NELT_[oNELT] = NIND
        JOBRET = -2
        JOB_[oJOB] = JOBRET
        return
    N_[oN] = NROW
    NELT_[oNELT] = NIND
    if _scmp(CODE, 'RUA') == 0:
        ISYM_[oISYM] = 0
    elif _scmp(CODE, 'RSA') == 0:
        ISYM_[oISYM] = 1
    else:
        JOBRET = -3
        JOB_[oJOB] = JOBRET
        return
    _rd5 = _io.read(IUNIT, PNTFMT)
    for I in range(1, N_[oN] + 1 + 1):
        JA_[oJA+I] = _rd5.next('I')
    _rd6 = _io.read(IUNIT, RINFMT)
    for I in range(1, NELT_[oNELT] + 1):
        IA_[oIA+I] = _rd6.next('I')
    JOBRET = 10
    if NNVLS > 0:
        _rd7 = _io.read(IUNIT, NVLFMT)
        for I in range(1, NELT_[oNELT] + 1):
            A_[oA+I] = _rd7.next('R')
        JOBRET = 0
    if _imod(JOB_[oJOB], 2) == 1:
        if NRHSLS > 0:
            _rd8 = _io.read(5, RHSFMT)
            for I in range(1, N_[oN] + 1):
                RHS_[oRHS+I] = _rd8.next('R')
            JOBRET = JOBRET + 1
        else:
            for I in range(1, N_[oN] + 1):
                RHS_[oRHS+I] = 0.0
    if JOB_[oJOB] == 2 or JOB_[oJOB] == 3:
        for I in range(1, N_[oN] + 1):
            SOLN_[oSOLN+I] = 0.0
    for ICOL in range(1, N_[oN] + 1):
        _p9 = 0
        while True:
            if _p9 == 0:
                IBGN = JA_[oJA+ICOL]
                IEND = JA_[oJA+ICOL+1] - 1
                for I in range(IBGN, IEND + 1):
                    if IA_[oIA+I] == ICOL:
                        ITEMP = IA_[oIA+I]
                        IA_[oIA+I] = IA_[oIA+IBGN]
                        IA_[oIA+IBGN] = ITEMP
                        TEMP = A_[oA+I]
                        A_[oA+I] = A_[oA+IBGN]
                        A_[oA+IBGN] = TEMP
                        _p9 = 40
                        _j = 40
                        break
                if _j:
                    _j = 0; continue
                _p9 = 40
            if _p9 == 40:
                IBGN = IBGN + 1
                if IBGN < IEND:
                    for I in range(IBGN, IEND + 1):
                        for J in range(I + 1, IEND + 1):
                            if IA_[oIA+I] > IA_[oIA+J]:
                                ITEMP = IA_[oIA+I]
                                IA_[oIA+I] = IA_[oIA+J]
                                IA_[oIA+J] = ITEMP
                                TEMP = A_[oA+I]
                                A_[oA+I] = A_[oA+J]
                                A_[oA+J] = TEMP
            break
    JOB_[oJOB] = JOBRET
    return
