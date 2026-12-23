def mc20ad(_NC, _MAXA, _A, _INUM, _JPTR, _JNUM, _JDISP):
    """Subsidiary to DSPLP"""
    NC = _NC[0][_NC[1]]
    MAXA = _MAXA[0][_MAXA[1]]
    JDISP = _JDISP[0][_JDISP[1]]
    ACE = ACEP = 0.0
    NULL = J = K = KR = I = JCE = ICE = LOC = ICEP = JCEP = JA = JB = 0
    A_, oA_ = _A
    oA = oA_ - 1
    INUM_, oINUM_ = _INUM
    oINUM = oINUM_ - 1
    JPTR_, oJPTR_ = _JPTR
    oJPTR = oJPTR_ - 1
    JNUM_, oJNUM_ = _JNUM
    oJNUM = oJNUM_ - 1
    _j = 0
    NULL = -JDISP
    _r1 = range(1, NC + 1)
    for J in _r1:
        JPTR_[oJPTR+J] = 0
    else: J = _r1.start + len(_r1)*_r1.step
    _r2 = range(1, MAXA + 1)
    for K in _r2:
        J = JNUM_[oJNUM+K] + JDISP
        JPTR_[oJPTR+J] = JPTR_[oJPTR+J] + 1
    else: K = _r2.start + len(_r2)*_r2.step
    K = 1
    _r3 = range(1, NC + 1)
    for J in _r3:
        KR = K + JPTR_[oJPTR+J]
        JPTR_[oJPTR+J] = K
        K = KR
    else: J = _r3.start + len(_r3)*_r3.step
    for I in range(1, MAXA + 1):
        JCE = JNUM_[oJNUM+I] + JDISP
        if JCE != 0:
            ACE = A_[oA+I]
            ICE = INUM_[oINUM+I]
            JNUM_[oJNUM+I] = NULL
            _r4 = range(1, MAXA + 1)
            for J in _r4:
                LOC = JPTR_[oJPTR+JCE]
                JPTR_[oJPTR+JCE] = JPTR_[oJPTR+JCE] + 1
                ACEP = A_[oA+LOC]
                ICEP = INUM_[oINUM+LOC]
                JCEP = JNUM_[oJNUM+LOC]
                A_[oA+LOC] = ACE
                INUM_[oINUM+LOC] = ICE
                JNUM_[oJNUM+LOC] = NULL
                if JCEP == NULL:
                    _j = 50
                    break
                ACE = ACEP
                ICE = ICEP
                JCE = JCEP + JDISP
            else: J = _r4.start + len(_r4)*_r4.step
            if _j:
                _j = 0; continue
    JA = 1
    _r5 = range(1, NC + 1)
    for J in _r5:
        JB = JPTR_[oJPTR+J]
        JPTR_[oJPTR+J] = JA
        JA = JB
    else: J = _r5.start + len(_r5)*_r5.step
    return
