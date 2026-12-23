def ddcst(_MAXORD, _MINT, _ISWFLG, _EL, _TQ):
    """DDCST sets coefficients used by the core integrator DDSTP."""
    MAXORD = _MAXORD[0][_MAXORD[1]]
    MINT = _MINT[0][_MINT[1]]
    ISWFLG = _ISWFLG[0][_ISWFLG[1]]
    SUM = 0.0
    I = J = MXRD = 0
    EL_, oEL_ = _EL
    oEL = oEL_ - 14
    TQ_, oTQ_ = _TQ
    oTQ = oTQ_ - 4
    FACTRL = [0.0]*12
    GAMMA = [0.0]*14
    FACTRL[0] = 1.0
    for I in range(2, MAXORD + 1):
        FACTRL[I-1] = I*FACTRL[I-2]
    if MINT == 1:
        GAMMA[0] = 1.0
        for I in range(1, MAXORD + 1 + 1):
            SUM = 0.0
            for J in range(1, I + 1):
                SUM = SUM - GAMMA[J-1]/(I - J + 2)
            GAMMA[I] = SUM
        EL_[oEL+14] = 1.0
        EL_[oEL+15] = 1.0
        EL_[oEL+28] = 1.0
        EL_[oEL+29] = 1.0
        for J in range(3, MAXORD + 1):
            EL_[oEL+J*13+2] = FACTRL[J-2]
            for I in range(3, J + 1):
                EL_[oEL+I+J*13] = (J - 1)*EL_[oEL+I+J*13-13] + EL_[oEL+I+J*13-14]
            EL_[oEL+J+J*13+1] = 1.0
        for J in range(2, MAXORD + 1):
            EL_[oEL+J*13+1] = EL_[oEL+J*13-12] + GAMMA[J-1]
            EL_[oEL+J*13+2] = 1.0
            for I in range(3, J + 1 + 1):
                EL_[oEL+I+J*13] = EL_[oEL+I+J*13]/((I - 1)*FACTRL[J-2])
        for J in range(1, MAXORD + 1):
            TQ_[oTQ+J*3+1] = -(1.0/(FACTRL[J-1]*GAMMA[J-1]))
            TQ_[oTQ+J*3+2] = -(1.0/GAMMA[J])
            TQ_[oTQ+J*3+3] = -(1.0/GAMMA[J+1])
    elif MINT == 2:
        EL_[oEL+14] = 1.0
        EL_[oEL+15] = 1.0
        for J in range(2, MAXORD + 1):
            EL_[oEL+J*13+1] = FACTRL[J-1]
            for I in range(2, J + 1):
                EL_[oEL+I+J*13] = J*EL_[oEL+I+J*13-13] + EL_[oEL+I+J*13-14]
            EL_[oEL+J+J*13+1] = 1.0
        SUM = 1.0
        for J in range(2, MAXORD + 1):
            SUM = SUM + 1.0/J
            for I in range(1, J + 1 + 1):
                EL_[oEL+I+J*13] = EL_[oEL+I+J*13]/(FACTRL[J-1]*SUM)
        for J in range(1, MAXORD + 1):
            if J > 1:
                TQ_[oTQ+J*3+1] = 1.0/FACTRL[J-2]
            TQ_[oTQ+J*3+2] = (J + 1)/EL_[oEL+J*13+1]
            TQ_[oTQ+J*3+3] = (J + 2)/EL_[oEL+J*13+1]
    if ISWFLG == 3:
        MXRD = min(MAXORD, 5)
        if MINT == 2:
            GAMMA[0] = 1.0
            for I in range(1, MXRD + 1):
                SUM = 0.0
                for J in range(1, I + 1):
                    SUM = SUM - GAMMA[J-1]/(I - J + 2)
                GAMMA[I] = SUM
        SUM = 1.0
        for I in range(2, MXRD + 1):
            SUM = SUM + 1.0/I
            EL_[oEL+1 + I+13] = -((I + 1)*SUM*GAMMA[I])
    return
