def dbnfac(_W, _NROWW, _NROW, _NBANDL, _NBANDU, _IFLAG):
    """Subsidiary to DBINT4 and DBINTK"""
    NROWW = _NROWW[0][_NROWW[1]]
    NROW = _NROW[0][_NROW[1]]
    NBANDL = _NBANDL[0][_NBANDL[1]]
    NBANDU = _NBANDU[0][_NBANDU[1]]
    IFLAG_, oIFLAG = _IFLAG
    I = IPK = J = JMAX = K = KMAX = MIDDLE = MIDMK = NROWM1 = 0
    FACTOR = PIVOT = 0.0
    W_, oW_ = _W
    s1W = NROWW
    oW = oW_ - s1W - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IFLAG_[oIFLAG] = 1
            MIDDLE = NBANDU + 1
            NROWM1 = NROW - 1
            _t2 = NROWM1
            if _t2 < 0:
                _p1 = 120
                continue
            if _t2 == 0:
                _p1 = 110
                continue
            _p1 = 10
            continue
        if _p1 == 10:
            if not NBANDL > 0:
                for I in range(1, NROWM1 + 1):
                    if W_[oW+MIDDLE+I*s1W] == 0.0:
                        _p1 = 120
                        _j = 120
                        break
                if _j:
                    _j = 0; continue
            else:
                if not NBANDU > 0:
                    for I in range(1, NROWM1 + 1):
                        PIVOT = W_[oW+MIDDLE+I*s1W]
                        if PIVOT == 0.0:
                            _p1 = 120
                            _j = 120
                            break
                        JMAX = min(NBANDL, NROW - I)
                        for J in range(1, JMAX + 1):
                            W_[oW+MIDDLE + J+I*s1W] = W_[oW+MIDDLE + J+I*s1W]/PIVOT
                    if _j:
                        _j = 0; continue
                    return
                for I in range(1, NROWM1 + 1):
                    PIVOT = W_[oW+MIDDLE+I*s1W]
                    if PIVOT == 0.0:
                        _p1 = 120
                        _j = 120
                        break
                    JMAX = min(NBANDL, NROW - I)
                    for J in range(1, JMAX + 1):
                        W_[oW+MIDDLE + J+I*s1W] = W_[oW+MIDDLE + J+I*s1W]/PIVOT
                    KMAX = min(NBANDU, NROW - I)
                    for K in range(1, KMAX + 1):
                        IPK = I + K
                        MIDMK = MIDDLE - K
                        FACTOR = W_[oW+MIDMK+IPK*s1W]
                        for J in range(1, JMAX + 1):
                            W_[oW+MIDMK + J+IPK*s1W] = W_[oW+MIDMK + J+IPK*s1W] - W_[oW+MIDDLE + J+I*s1W]*FACTOR
                if _j:
                    _j = 0; continue
            _p1 = 110
        if _p1 == 110:
            if W_[oW+MIDDLE+NROW*s1W] != 0.0:
                return
            _p1 = 120
        if _p1 == 120:
            IFLAG_[oIFLAG] = 2
            return
        break
