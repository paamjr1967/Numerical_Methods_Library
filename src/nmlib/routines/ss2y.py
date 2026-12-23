from .qs2i1r import qs2i1r

def ss2y(_N, _NELT, _IA, _JA, _A, _ISYM):
    """SLAP Triad to SLAP Column Format Converter. Routine to convert from the SLAP Triad to SLAP Column format."""
    N = _N[0][_N[1]]
    NELT = _NELT[0][_NELT[1]]
    ISYM = _ISYM[0][_ISYM[1]]
    TEMP = 0.0
    I = IBGN = ICOL = IEND = ITEMP = J = 0
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    _j = 0
    if JA_[oJA+N+1] == NELT + 1:
        return
    qs2i1r(_JA, _IA, _A, _NELT, ([1], 0))
    JA_[oJA+1] = 1
    for ICOL in range(1, N):
        for J in range(JA_[oJA+ICOL] + 1, NELT + 1):
            if JA_[oJA+J] != ICOL:
                JA_[oJA+ICOL+1] = J
                _j = 20
                break
        if _j:
            _j = 0; continue
    JA_[oJA+N+1] = NELT + 1
    JA_[oJA+N+2] = 0
    for ICOL in range(1, N + 1):
        _p1 = 0
        while True:
            if _p1 == 0:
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
                        _p1 = 40
                        _j = 40
                        break
                if _j:
                    _j = 0; continue
                _p1 = 40
            if _p1 == 40:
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
    return
