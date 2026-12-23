def ssilus(_N, _NELT, _IA, _JA, _A, _ISYM, _NL, _IL, _JL, _L, _DINV, _NU, _IU, _JU, _U, _NROW, _NCOL):
    """Incomplete LU Decomposition Preconditioner SLAP Set Up. Routine to generate the incomplete LDU decomposition of a matrix.  The unit lower triangular factor L is stored by rows and the unit upper triangular factor U is stored by columns.  The inverse of the diagonal matrix D is stored. No fill in is allowed."""
    N = _N[0][_N[1]]
    NELT = _NELT[0][_NELT[1]]
    ISYM = _ISYM[0][_ISYM[1]]
    NL = _NL[0][_NL[1]]
    NU = _NU[0][_NU[1]]
    TEMP = 0.0
    I = IBGN = ICOL = IEND = INDX = INDX1 = INDX2 = INDXC1 = INDXC2 = INDXR1 = INDXR2 = IROW = 0
    ITEMP = J = JBGN = JEND = JTEMP = K = KC = KR = 0
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    IL_, oIL_ = _IL
    oIL = oIL_ - 1
    JL_, oJL_ = _JL
    oJL = oJL_ - 1
    L_, oL_ = _L
    oL = oL_ - 1
    DINV_, oDINV_ = _DINV
    oDINV = oDINV_ - 1
    IU_, oIU_ = _IU
    oIU = oIU_ - 1
    JU_, oJU_ = _JU
    oJU = oJU_ - 1
    U_, oU_ = _U
    oU = oU_ - 1
    NROW_, oNROW_ = _NROW
    oNROW = oNROW_ - 1
    NCOL_, oNCOL_ = _NCOL
    oNCOL = oNCOL_ - 1
    _j = 0
    for I in range(1, N + 1):
        NROW_[oNROW+I] = 0
        NCOL_[oNCOL+I] = 0
    for ICOL in range(1, N + 1):
        JBGN = JA_[oJA+ICOL] + 1
        JEND = JA_[oJA+ICOL+1] - 1
        if JBGN <= JEND:
            for J in range(JBGN, JEND + 1):
                if IA_[oIA+J] < ICOL:
                    NCOL_[oNCOL+ICOL] = NCOL_[oNCOL+ICOL] + 1
                else:
                    NROW_[oNROW+IA_[oIA+J]] = NROW_[oNROW+IA_[oIA+J]] + 1
                    if ISYM != 0:
                        NCOL_[oNCOL+IA_[oIA+J]] = NCOL_[oNCOL+IA_[oIA+J]] + 1
    JU_[oJU+1] = 1
    IL_[oIL+1] = 1
    for ICOL in range(1, N + 1):
        IL_[oIL+ICOL+1] = IL_[oIL+ICOL] + NROW_[oNROW+ICOL]
        JU_[oJU+ICOL+1] = JU_[oJU+ICOL] + NCOL_[oNCOL+ICOL]
        NROW_[oNROW+ICOL] = IL_[oIL+ICOL]
        NCOL_[oNCOL+ICOL] = JU_[oJU+ICOL]
    for ICOL in range(1, N + 1):
        DINV_[oDINV+ICOL] = A_[oA+JA_[oJA+ICOL]]
        JBGN = JA_[oJA+ICOL] + 1
        JEND = JA_[oJA+ICOL+1] - 1
        if JBGN <= JEND:
            for J in range(JBGN, JEND + 1):
                IROW = IA_[oIA+J]
                if IROW < ICOL:
                    IU_[oIU+NCOL_[oNCOL+ICOL]] = IROW
                    U_[oU+NCOL_[oNCOL+ICOL]] = A_[oA+J]
                    NCOL_[oNCOL+ICOL] = NCOL_[oNCOL+ICOL] + 1
                else:
                    JL_[oJL+NROW_[oNROW+IROW]] = ICOL
                    L_[oL+NROW_[oNROW+IROW]] = A_[oA+J]
                    NROW_[oNROW+IROW] = NROW_[oNROW+IROW] + 1
                    if ISYM != 0:
                        IU_[oIU+NCOL_[oNCOL+IROW]] = ICOL
                        U_[oU+NCOL_[oNCOL+IROW]] = A_[oA+J]
                        NCOL_[oNCOL+IROW] = NCOL_[oNCOL+IROW] + 1
    for K in range(2, N + 1):
        JBGN = JU_[oJU+K]
        JEND = JU_[oJU+K+1] - 1
        if JBGN < JEND:
            for J in range(JBGN, JEND):
                for I in range(J + 1, JEND + 1):
                    if IU_[oIU+J] > IU_[oIU+I]:
                        ITEMP = IU_[oIU+J]
                        IU_[oIU+J] = IU_[oIU+I]
                        IU_[oIU+I] = ITEMP
                        TEMP = U_[oU+J]
                        U_[oU+J] = U_[oU+I]
                        U_[oU+I] = TEMP
        IBGN = IL_[oIL+K]
        IEND = IL_[oIL+K+1] - 1
        if IBGN < IEND:
            for I in range(IBGN, IEND):
                for J in range(I + 1, IEND + 1):
                    if JL_[oJL+I] > JL_[oJL+J]:
                        JTEMP = JU_[oJU+I]
                        JU_[oJU+I] = JU_[oJU+J]
                        JU_[oJU+J] = JTEMP
                        TEMP = L_[oL+I]
                        L_[oL+I] = L_[oL+J]
                        L_[oL+J] = TEMP
    for I in range(2, N + 1):
        INDX1 = IL_[oIL+I]
        INDX2 = IL_[oIL+I+1] - 1
        if not INDX1 > INDX2:
            for INDX in range(INDX1, INDX2 + 1):
                _p1 = 0
                while True:
                    if _p1 == 0:
                        if INDX != INDX1:
                            INDXR1 = INDX1
                            INDXR2 = INDX - 1
                            INDXC1 = JU_[oJU+JL_[oJL+INDX]]
                            INDXC2 = JU_[oJU+JL_[oJL+INDX]+1] - 1
                            if INDXC1 > INDXC2:
                                _p1 = 180
                                continue
                            while True:
                                KR = JL_[oJL+INDXR1]
                                while True:
                                    KC = IU_[oIU+INDXC1]
                                    if KR > KC:
                                        INDXC1 = INDXC1 + 1
                                        if INDXC1 <= INDXC2:
                                            continue
                                    elif KR < KC:
                                        INDXR1 = INDXR1 + 1
                                        if INDXR1 <= INDXR2:
                                            _j = 160
                                            break
                                    elif KR == KC:
                                        L_[oL+INDX] = L_[oL+INDX] - L_[oL+INDXR1]*DINV_[oDINV+KC]*U_[oU+INDXC1]
                                        INDXR1 = INDXR1 + 1
                                        INDXC1 = INDXC1 + 1
                                        if INDXR1 <= INDXR2 and INDXC1 <= INDXC2:
                                            _j = 160
                                            break
                                    break
                                if _j:
                                    _j = 0; continue
                                break
                        _p1 = 180
                    if _p1 == 180:
                        L_[oL+INDX] = L_[oL+INDX]/DINV_[oDINV+JL_[oJL+INDX]]
                    break
        INDX1 = JU_[oJU+I]
        INDX2 = JU_[oJU+I+1] - 1
        if not INDX1 > INDX2:
            for INDX in range(INDX1, INDX2 + 1):
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if INDX != INDX1:
                            INDXC1 = INDX1
                            INDXC2 = INDX - 1
                            INDXR1 = IL_[oIL+IU_[oIU+INDX]]
                            INDXR2 = IL_[oIL+IU_[oIU+INDX]+1] - 1
                            if INDXR1 > INDXR2:
                                _p2 = 240
                                continue
                            while True:
                                KR = JL_[oJL+INDXR1]
                                while True:
                                    KC = IU_[oIU+INDXC1]
                                    if KR > KC:
                                        INDXC1 = INDXC1 + 1
                                        if INDXC1 <= INDXC2:
                                            continue
                                    elif KR < KC:
                                        INDXR1 = INDXR1 + 1
                                        if INDXR1 <= INDXR2:
                                            _j = 210
                                            break
                                    elif KR == KC:
                                        U_[oU+INDX] = U_[oU+INDX] - L_[oL+INDXR1]*DINV_[oDINV+KC]*U_[oU+INDXC1]
                                        INDXR1 = INDXR1 + 1
                                        INDXC1 = INDXC1 + 1
                                        if INDXR1 <= INDXR2 and INDXC1 <= INDXC2:
                                            _j = 210
                                            break
                                    break
                                if _j:
                                    _j = 0; continue
                                break
                        _p2 = 240
                    if _p2 == 240:
                        U_[oU+INDX] = U_[oU+INDX]/DINV_[oDINV+IU_[oIU+INDX]]
                    break
        INDXR1 = IL_[oIL+I]
        INDXR2 = IL_[oIL+I+1] - 1
        if not INDXR1 > INDXR2:
            INDXC1 = JU_[oJU+I]
            INDXC2 = JU_[oJU+I+1] - 1
            if INDXC1 > INDXC2:
                continue
            while True:
                KR = JL_[oJL+INDXR1]
                while True:
                    KC = IU_[oIU+INDXC1]
                    if KR > KC:
                        INDXC1 = INDXC1 + 1
                        if INDXC1 <= INDXC2:
                            continue
                    elif KR < KC:
                        INDXR1 = INDXR1 + 1
                        if INDXR1 <= INDXR2:
                            _j = 270
                            break
                    elif KR == KC:
                        DINV_[oDINV+I] = DINV_[oDINV+I] - L_[oL+INDXR1]*DINV_[oDINV+KC]*U_[oU+INDXC1]
                        INDXR1 = INDXR1 + 1
                        INDXC1 = INDXC1 + 1
                        if INDXR1 <= INDXR2 and INDXC1 <= INDXC2:
                            _j = 270
                            break
                    break
                if _j:
                    _j = 0; continue
                break
    for I in range(1, N + 1):
        DINV_[oDINV+I] = 1.0/DINV_[oDINV+I]
    return
