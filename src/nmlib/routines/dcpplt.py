from .._rt import _imod, _io, _setsub

def dcpplt(_N, _NELT, _IA, _JA, _A, _ISYM, _IUNIT):
    """Printer Plot of SLAP Column Format Matrix. Routine to print out a SLAP Column format matrix in a 'printer plot' graphical representation."""
    N = _N[0][_N[1]]
    NELT = _NELT[0][_NELT[1]]
    ISYM = _ISYM[0][_ISYM[1]]
    IUNIT = _IUNIT[0][_IUNIT[1]]
    I = ICOL = IROW = J = JBGN = JEND = NMAX = 0
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    CHMAT = ['                                                                                                                                                                                                                                 ']*225
    NMAX = min(225, N)
    for I in range(1, NMAX + 1):
        CHMAT[I-1] = _setsub(CHMAT[I-1], 1, NMAX, ' ')
    for ICOL in range(1, NMAX + 1):
        JBGN = JA_[oJA+ICOL]
        JEND = JA_[oJA+ICOL+1] - 1
        for J in range(JBGN, JEND + 1):
            IROW = IA_[oIA+J]
            if IROW <= NMAX:
                if ISYM != 0:
                    if A_[oA+J] == 0.0:
                        CHMAT[IROW-1] = _setsub(CHMAT[IROW-1], ICOL, ICOL, '0')
                    elif A_[oA+J] > 0.0:
                        CHMAT[IROW-1] = _setsub(CHMAT[IROW-1], ICOL, ICOL, '#')
                    else:
                        CHMAT[IROW-1] = _setsub(CHMAT[IROW-1], ICOL, ICOL, '*')
                if IROW == ICOL:
                    if A_[oA+J] == 0.0:
                        CHMAT[IROW-1] = _setsub(CHMAT[IROW-1], ICOL, ICOL, '0')
                    elif A_[oA+J] > 0.0:
                        CHMAT[IROW-1] = _setsub(CHMAT[IROW-1], ICOL, ICOL, 'D')
                    else:
                        CHMAT[IROW-1] = _setsub(CHMAT[IROW-1], ICOL, ICOL, 'N')
                else:
                    if A_[oA+J] == 0.0:
                        CHMAT[IROW-1] = _setsub(CHMAT[IROW-1], ICOL, ICOL, '0')
                    elif A_[oA+J] > 0.0:
                        CHMAT[IROW-1] = _setsub(CHMAT[IROW-1], ICOL, ICOL, '#')
                    else:
                        CHMAT[IROW-1] = _setsub(CHMAT[IROW-1], ICOL, ICOL, '*')
    _io.write(IUNIT, "/'**** Picture of Column SLAP matrix follows ****'/             ' N, NELT and Density = ',2I10,D16.7", [N, NELT, float(NELT)/(N*N)])
    _io.write(IUNIT, '4X,225(I1)', [*[_x for I_i in range(1, NMAX + 1) for _x in [_imod(I_i, 10)]]])
    _r1 = range(1, NMAX + 1)
    for IROW in _r1:
        _io.write(IUNIT, '1X,I3,A', [IROW, CHMAT[IROW-1][:NMAX]])
    else: IROW = _r1.start + len(_r1)*_r1.step
    return
