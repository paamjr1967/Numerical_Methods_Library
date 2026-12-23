from .._rt import _io

def dtout(_N, _NELT, _IA, _JA, _A, _ISYM, _SOLN, _RHS, _IUNIT, _JOB):
    """Write out SLAP Triad Format Linear System. Routine to write out a SLAP Triad format matrix and right hand side and solution to the system, if known."""
    N = _N[0][_N[1]]
    NELT = _NELT[0][_NELT[1]]
    ISYM = _ISYM[0][_ISYM[1]]
    IUNIT = _IUNIT[0][_IUNIT[1]]
    JOB = _JOB[0][_JOB[1]]
    I = IRHS = ISOLN = 0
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
    IRHS = 0
    ISOLN = 0
    if JOB == 1 or JOB == 3:
        IRHS = 1
    if JOB > 1:
        ISOLN = 1
    _io.write(IUNIT, '5I10', [N, NELT, ISYM, IRHS, ISOLN])
    for I in range(1, NELT + 1):
        _io.write(IUNIT, '1X,I5,1X,I5,1X,D16.7', [IA_[oIA+I], JA_[oJA+I], A_[oA+I]])
    if IRHS == 1:
        _io.write(IUNIT, '1X,D16.7', [*[_x for I_i in range(1, N + 1) for _x in [RHS_[oRHS+I_i]]]])
    if ISOLN == 1:
        _io.write(IUNIT, '1X,D16.7', [*[_x for I_i in range(1, N + 1) for _x in [SOLN_[oSOLN+I_i]]]])
    return
