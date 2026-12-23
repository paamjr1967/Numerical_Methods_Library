from .iploc import iploc
from .xermsg import xermsg

ZERO = 0.0

def pnnzrs(_I, _XVAL, _IPLACE, _SX, _IX, _IRCX):
    """Subsidiary to SPLP"""
    I_, oI = _I
    XVAL_, oXVAL = _XVAL
    IPLACE_, oIPLACE = _IPLACE
    IRCX = _IRCX[0][_IRCX[1]]
    IOPT = NERR = LMX = L = J = LL = LPG = ISTART = IEND = IPL = IDIFF = NP = 0
    ILAST = IL = I1 = II = N20046 = IPPLOC = 0
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    IX_, oIX_ = _IX
    oIX = oIX_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            IOPT = 1
            if IRCX == 0:
                NERR = 55
                xermsg((['SLATEC'], 0), (['PNNZRS'], 0), (['IRCX=0.'], 0), ([NERR], 0), ([IOPT], 0))
            LMX = IX_[oIX+1]
            if IRCX < 0:
                if IX_[oIX+2] < -IRCX or IX_[oIX+3] < abs(I_[oI]):
                    NERR = 55
                    xermsg((['SLATEC'], 0), (['PNNZRS'], 0), (['SUBSCRIPTS FOR ARRAY ELEMENT TO BE ACCESSED WERE OUT OF ' + 'BOUNDS.'], 0), ([NERR], 0), ([IOPT], 0))
                L = IX_[oIX+3]
            else:
                if IRCX > IX_[oIX+3] or abs(I_[oI]) > IX_[oIX+2]:
                    NERR = 55
                    xermsg((['SLATEC'], 0), (['PNNZRS'], 0), (['SUBSCRIPTS FOR ARRAY ELEMENT TO BE ACCESSED WERE OUT OF ' + 'BOUNDS.'], 0), ([NERR], 0), ([IOPT], 0))
                L = IX_[oIX+2]
            J = abs(IRCX)
            LL = IX_[oIX+3] + 4
            LPG = LMX - LL
            if IRCX > 0:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if I_[oI] <= 0:
                            if J == 1:
                                IPLACE_[oIPLACE] = LL + 1
                            else:
                                IPLACE_[oIPLACE] = IX_[oIX+J+3] + 1
                        I_[oI] = abs(I_[oI])
                        if J == 1:
                            ISTART = LL + 1
                        else:
                            ISTART = IX_[oIX+J+3] + 1
                        IEND = IX_[oIX+J+4]
                        if ISTART > IPLACE_[oIPLACE] or IPLACE_[oIPLACE] > IEND:
                            if J == 1:
                                IPLACE_[oIPLACE] = LL + 1
                            else:
                                IPLACE_[oIPLACE] = IX_[oIX+J+3] + 1
                        IPL = iploc(_IPLACE, _SX, _IX)
                        IDIFF = LMX - IPL
                        if IDIFF <= 1 and IX_[oIX+LMX-1] > 0:
                            IPLACE_[oIPLACE] = IPLACE_[oIPLACE] + IDIFF + 1
                            IPL = iploc(_IPLACE, _SX, _IX)
                        NP = abs(IX_[oIX+LMX-1])
                        _p2 = 20036
                        continue
                    if _p2 == 20035:
                        if ILAST == IEND:
                            I_[oI] = 0
                            XVAL_[oXVAL] = ZERO
                            IL = IL + 1
                            if IL == LMX - 1:
                                IL = IL + 2
                            IPLACE_[oIPLACE] = (NP - 1)*LPG + IL
                            return
                        _p2 = 20036
                    if _p2 == 20036:
                        ILAST = min(IEND, NP*LPG + LL - 2)
                        IL = iploc(([ILAST], 0), _SX, _IX)
                        IL = min(IL, LMX - 2)
                        while True:
                            if not (IPL >= IL or IX_[oIX+IPL] > I_[oI] and SX_[oSX+IPL] != ZERO):
                                IPL = IPL + 1
                                continue
                            break
                        if IX_[oIX+IPL] > I_[oI] and SX_[oSX+IPL] != ZERO and IPL <= IL:
                            I_[oI] = IX_[oIX+IPL]
                            XVAL_[oXVAL] = SX_[oSX+IPL]
                            IPLACE_[oIPLACE] = (NP - 1)*LPG + IPL
                            return
                        IPL = LL + 1
                        NP = NP + 1
                        _p2 = 20035
                        continue
                    break
            I_[oI] = abs(I_[oI])
            if I_[oI] == L:
                I_[oI] = 0
                XVAL_[oXVAL] = ZERO
                return
            I1 = I_[oI] + 1
            II = I1
            N20046 = L
            _p1 = 20047
            continue
        if _p1 == 20046:
            II = II + 1
            _p1 = 20047
        if _p1 == 20047:
            if N20046 - II < 0:
                I_[oI] = 0
                XVAL_[oXVAL] = ZERO
                return
            if II == 1:
                IPPLOC = LL + 1
            else:
                IPPLOC = IX_[oIX+II+3] + 1
            IEND = IX_[oIX+II+4]
            IPL = iploc(([IPPLOC], 0), _SX, _IX)
            IDIFF = LMX - IPL
            if IDIFF <= 1 and IX_[oIX+LMX-1] > 0:
                IPPLOC = IPPLOC + IDIFF + 1
                IPL = iploc(([IPPLOC], 0), _SX, _IX)
            NP = abs(IX_[oIX+LMX-1])
            _p1 = 20057
            continue
        if _p1 == 20056:
            if ILAST == IEND:
                _p1 = 20058
                continue
            _p1 = 20057
        if _p1 == 20057:
            ILAST = min(IEND, NP*LPG + LL - 2)
            IL = iploc(([ILAST], 0), _SX, _IX)
            IL = min(IL, LMX - 2)
            while True:
                if not (IPL >= IL or IX_[oIX+IPL] >= J):
                    IPL = IPL + 1
                    continue
                break
            if IX_[oIX+IPL] == J and SX_[oSX+IPL] != ZERO and IPL <= IL:
                I_[oI] = II
                XVAL_[oXVAL] = SX_[oSX+IPL]
                return
            if IX_[oIX+IPL] >= J:
                ILAST = IEND
            IPL = LL + 1
            NP = NP + 1
            _p1 = 20056
            continue
        if _p1 == 20058:
            _p1 = 20046
            continue
        break
