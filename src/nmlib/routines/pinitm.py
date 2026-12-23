from .xermsg import xermsg

ZERO = 0.0
ONE = 1.0

def pinitm(_M, _N, _SX, _IX, _LMX, _IPAGEF):
    """Subsidiary to SPLP"""
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    LMX = _LMX[0][_LMX[1]]
    IPAGEF = _IPAGEF[0][_IPAGEF[1]]
    IOPT = NERR = LP4 = I = N20008 = N20012 = 0
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    IX_, oIX_ = _IX
    oIX = oIX_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            IOPT = 1
            if M <= 0 or N <= 0:
                NERR = 55
                xermsg((['SLATEC'], 0), (['PINITM'], 0), (['MATRIX DIMENSION M OR N .LE. 0.'], 0), ([NERR], 0), ([IOPT], 0))
            if LMX < N + 7:
                NERR = 55
                xermsg((['SLATEC'], 0), (['PINITM'], 0), (['THE VALUE OF LMX IS TOO SMALL.'], 0), ([NERR], 0), ([IOPT], 0))
            SX_[oSX+1] = ZERO
            SX_[oSX+2] = ZERO
            SX_[oSX+3] = float(IPAGEF)
            IX_[oIX+1] = LMX
            IX_[oIX+2] = M
            IX_[oIX+3] = N
            IX_[oIX+4] = 0
            SX_[oSX+LMX-1] = ZERO
            SX_[oSX+LMX] = -ONE
            IX_[oIX+LMX-1] = -1
            LP4 = N + 4
            I = 4
            N20008 = LP4
            _p1 = 20009
            continue
        if _p1 == 20008:
            I = I + 1
            _p1 = 20009
        if _p1 == 20009:
            if not N20008 - I < 0:
                SX_[oSX+I] = ZERO
                _p1 = 20008
                continue
            I = 5
            N20012 = LP4
            _p1 = 20013
            continue
        if _p1 == 20012:
            I = I + 1
            _p1 = 20013
        if _p1 == 20013:
            if N20012 - I < 0:
                SX_[oSX+N+5] = ZERO
                IX_[oIX+N+5] = 0
                IX_[oIX+LMX] = 0
                return
            IX_[oIX+I] = LP4
            _p1 = 20012
            continue
        break
