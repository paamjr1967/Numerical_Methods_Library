def dbnslv(_W, _NROWW, _NROW, _NBANDL, _NBANDU, _B):
    """Subsidiary to DBINT4 and DBINTK"""
    NROWW = _NROWW[0][_NROWW[1]]
    NROW = _NROW[0][_NROW[1]]
    NBANDL = _NBANDL[0][_NBANDL[1]]
    NBANDU = _NBANDU[0][_NBANDU[1]]
    I = J = JMAX = MIDDLE = NROWM1 = 0
    W_, oW_ = _W
    s1W = NROWW
    oW = oW_ - s1W - 1
    B_, oB_ = _B
    oB = oB_ - 1
    MIDDLE = NBANDU + 1
    if NROW == 1:
        B_[oB+1] = B_[oB+1]/W_[oW+MIDDLE+s1W]
        return
    NROWM1 = NROW - 1
    if NBANDL != 0:
        _r1 = range(1, NROWM1 + 1)
        for I in _r1:
            JMAX = min(NBANDL, NROW - I)
            for J in range(1, JMAX + 1):
                B_[oB+I + J] = B_[oB+I + J] - B_[oB+I]*W_[oW+MIDDLE + J+I*s1W]
        else: I = _r1.start + len(_r1)*_r1.step
    if not NBANDU > 0:
        _r2 = range(1, NROW + 1)
        for I in _r2:
            B_[oB+I] = B_[oB+I]/W_[oW+I*s1W+1]
        else: I = _r2.start + len(_r2)*_r2.step
        return
    I = NROW
    while True:
        B_[oB+I] = B_[oB+I]/W_[oW+MIDDLE+I*s1W]
        JMAX = min(NBANDU, I - 1)
        for J in range(1, JMAX + 1):
            B_[oB+I - J] = B_[oB+I - J] - B_[oB+I]*W_[oW+MIDDLE - J+I*s1W]
        I = I - 1
        if I > 1:
            continue
        break
    B_[oB+1] = B_[oB+1]/W_[oW+MIDDLE+s1W]
    return
