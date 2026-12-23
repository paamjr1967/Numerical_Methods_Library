from .._rt import _io

def dtin(_N, _NELT, _IA, _JA, _A, _ISYM, _SOLN, _RHS, _IUNIT, _JOB):
    """Read in SLAP Triad Format Linear System. Routine to read in a SLAP Triad format matrix and right hand side and solution to the system, if known."""
    N_, oN = _N
    NELT_, oNELT = _NELT
    ISYM_, oISYM = _ISYM
    IUNIT = _IUNIT[0][_IUNIT[1]]
    JOB_, oJOB = _JOB
    I = IRHS = ISOLN = JOBRET = NELTMX = 0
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
    NELTMX = NELT_[oNELT]
    _rd1 = _io.read(IUNIT, '5I10')
    N_[oN] = _rd1.next('I')
    NELT_[oNELT] = _rd1.next('I')
    ISYM_[oISYM] = _rd1.next('I')
    IRHS = _rd1.next('I')
    ISOLN = _rd1.next('I')
    NELT_[oNELT] = min(NELT_[oNELT], NELTMX)
    for I in range(1, NELT_[oNELT] + 1):
        _rd2 = _io.read(IUNIT, '1X,I5,1X,I5,1X,D16.7')
        IA_[oIA+I] = _rd2.next('I')
        JA_[oJA+I] = _rd2.next('I')
        A_[oA+I] = _rd2.next('D')
    JOBRET = 0
    if JOB_[oJOB] == 1 or JOB_[oJOB] == 3:
        if IRHS == 1:
            JOBRET = 1
            _rd3 = _io.read(IUNIT, '1X,D16.7')
            for I in range(1, N_[oN] + 1):
                RHS_[oRHS+I] = _rd3.next('D')
        else:
            for I in range(1, N_[oN] + 1):
                RHS_[oRHS+I] = 0.0
    if JOB_[oJOB] > 1:
        if ISOLN == 1:
            JOBRET = JOBRET + 2
            _rd4 = _io.read(IUNIT, '1X,D16.7')
            for I in range(1, N_[oN] + 1):
                SOLN_[oSOLN+I] = _rd4.next('D')
        else:
            for I in range(1, N_[oN] + 1):
                SOLN_[oSOLN+I] = 0.0
    JOB_[oJOB] = JOBRET
    return
