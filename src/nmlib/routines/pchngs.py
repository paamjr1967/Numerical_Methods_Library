from .._rt import _imod
from .iploc import iploc
from .prwpge import prwpge
from .xermsg import xermsg

ZERO = 0.0
ONE = 1.0

def pchngs(_II, _XVAL, _IPLACE, _SX, _IX, _IRCX):
    """Subsidiary to SPLP"""
    II_, oII = _II
    XVAL = _XVAL[0][_XVAL[1]]
    IPLACE_, oIPLACE = _IPLACE
    IRCX = _IRCX[0][_IRCX[1]]
    SXLAST = SXVAL = 0.0
    IOPT = NERR = LMX = I = J = LL = LPG = IEND = IPL = NP = ILAST = IL = 0
    IXLAST = ISTART = K = JJ = KEY = JSTART = N20055 = 0
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    IX_, oIX_ = _IX
    oIX = oIX_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            IOPT = 1
            if II_[oII] == 0:
                return
            if IRCX == 0:
                NERR = 55
                xermsg((['SLATEC'], 0), (['PCHNGS'], 0), (['IRCX=0.'], 0), ([NERR], 0), ([IOPT], 0))
            LMX = IX_[oIX+1]
            if IRCX < 0:
                if IX_[oIX+2] < -IRCX or IX_[oIX+3] < abs(II_[oII]):
                    NERR = 55
                    xermsg((['SLATEC'], 0), (['PCHNGS'], 0), (['SUBSCRIPTS FOR ARRAY ELEMENT TO BE ACCESSED WERE OUT OF ' + 'BOUNDS.'], 0), ([NERR], 0), ([IOPT], 0))
            else:
                if IX_[oIX+3] < IRCX or IX_[oIX+2] < abs(II_[oII]):
                    NERR = 55
                    xermsg((['SLATEC'], 0), (['PCHNGS'], 0), (['SUBSCRIPTS FOR ARRAY ELEMENT TO BE ACCESSED WERE OUT OF ' + 'BOUNDS.'], 0), ([NERR], 0), ([IOPT], 0))
            if IRCX > 0:
                I = abs(II_[oII])
                J = abs(IRCX)
            else:
                I = abs(IRCX)
                J = abs(II_[oII])
            LL = IX_[oIX+3] + 4
            II_[oII] = abs(II_[oII])
            LPG = LMX - LL
            if J == 1:
                IPLACE_[oIPLACE] = LL + 1
            else:
                IPLACE_[oIPLACE] = IX_[oIX+J+3] + 1
            IEND = IX_[oIX+J+4]
            IPL = iploc(_IPLACE, _SX, _IX)
            NP = abs(IX_[oIX+LMX-1])
            _p1 = 20021
            continue
        if _p1 == 20020:
            if ILAST == IEND:
                _p1 = 20022
                continue
            _p1 = 20021
        if _p1 == 20021:
            ILAST = min(IEND, NP*LPG + LL - 2)
            IL = iploc(([ILAST], 0), _SX, _IX)
            IL = min(IL, LMX - 2)
            while True:
                if not (IPL >= IL or IX_[oIX+IPL] >= I):
                    IPL = IPL + 1
                    continue
                break
            if IX_[oIX+IPL] == I and IPL <= IL:
                SX_[oSX+IPL] = XVAL
                SX_[oSX+LMX] = ONE
                return
            if IX_[oIX+IPL] > I and IPL <= IL:
                ILAST = IEND
            if ILAST != IEND:
                IPL = LL + 1
                NP = NP + 1
            _p1 = 20020
            continue
        if _p1 == 20022:
            if IPL > IL or IPL == IL and I > IX_[oIX+IPL]:
                IPL = IL + 1
                if IPL == LMX - 1:
                    IPL = IPL + 2
            IPLACE_[oIPLACE] = (NP - 1)*LPG + IPL
            if IPL <= LMX or IX_[oIX+LMX-1] >= 0:
                IPL = iploc(_IPLACE, _SX, _IX)
            IEND = IX_[oIX+LL]
            NP = abs(IX_[oIX+LMX-1])
            SXVAL = XVAL
            _p1 = 20038
            continue
        if _p1 == 20037:
            if IX_[oIX+LMX-1] <= 0:
                _p1 = 20039
                continue
            _p1 = 20038
        if _p1 == 20038:
            ILAST = min(IEND, NP*LPG + LL - 2)
            IL = iploc(([ILAST], 0), _SX, _IX)
            IL = min(IL, LMX - 2)
            SXLAST = SX_[oSX+IL]
            IXLAST = IX_[oIX+IL]
            ISTART = IPL + 1
            if ISTART <= IL:
                K = ISTART + IL
                _r2 = range(ISTART, IL + 1)
                for JJ in _r2:
                    SX_[oSX+K - JJ] = SX_[oSX+K - JJ-1]
                    IX_[oIX+K - JJ] = IX_[oIX+K - JJ-1]
                else: JJ = _r2.start + len(_r2)*_r2.step
                SX_[oSX+LMX] = ONE
            if IPL <= LMX:
                SX_[oSX+IPL] = SXVAL
                IX_[oIX+IPL] = I
                SXVAL = SXLAST
                I = IXLAST
                SX_[oSX+LMX] = ONE
                if IX_[oIX+LMX-1] > 0:
                    IPL = LL + 1
                    NP = NP + 1
            _p1 = 20037
            continue
        if _p1 == 20039:
            NP = abs(IX_[oIX+LMX-1])
            IL = IL + 1
            if IL == LMX - 1:
                IX_[oIX+LMX-1] = NP
                SX_[oSX+LMX] = ZERO
                KEY = 2
                prwpge(([KEY], 0), ([NP], 0), ([LPG], 0), _SX, _IX)
                SX_[oSX+LMX] = ONE
                IPL = LL + 1
                NP = NP + 1
                IX_[oIX+LMX-1] = -NP
                SX_[oSX+IPL] = SXVAL
                IX_[oIX+IPL] = I
            else:
                if IPL != IL:
                    SX_[oSX+IL] = SXVAL
                    IX_[oIX+IL] = I
                    SX_[oSX+LMX] = ONE
            JSTART = J + 4
            JJ = JSTART
            N20055 = LL
            _p1 = 20056
            continue
        if _p1 == 20055:
            JJ = JJ + 1
            _p1 = 20056
        if _p1 == 20056:
            if N20055 - JJ < 0:
                IPL = iploc(_IPLACE, _SX, _IX)
                return
            IX_[oIX+JJ] = IX_[oIX+JJ] + 1
            if _imod(IX_[oIX+JJ] - LL, LPG) == LPG - 1:
                IX_[oIX+JJ] = IX_[oIX+JJ] + 2
            _p1 = 20055
            continue
        break
