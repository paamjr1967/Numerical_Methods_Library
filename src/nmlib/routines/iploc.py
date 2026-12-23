from .._rt import _idiv, _imod
from .prwpge import prwpge
from .xermsg import xermsg

def iploc(_LOC, _SX, _IX):
    """Subsidiary to SPLP"""
    IPLOC = 0
    LOC = _LOC[0][_LOC[1]]
    K = LMX = LMXM1 = LPG = ITEMP = IPAGE = NP = KEY = 0
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    IX_, oIX_ = _IX
    oIX = oIX_ - 1
    if LOC <= 0:
        xermsg((['SLATEC'], 0), (['IPLOC'], 0), (['A value of LOC, the first argument, .LE. 0 was encountered'], 0), ([55], 0), ([1], 0))
        IPLOC = 0
        return IPLOC
    K = IX_[oIX+3] + 4
    LMX = IX_[oIX+1]
    LMXM1 = LMX - 1
    if LOC <= K:
        IPLOC = LOC
        return IPLOC
    LPG = LMX - K
    ITEMP = LOC - K - 1
    IPAGE = _idiv(ITEMP, LPG) + 1
    IPLOC = _imod(ITEMP, LPG) + K + 1
    NP = abs(IX_[oIX+LMXM1])
    if IPAGE != NP:
        if SX_[oSX+LMX] == 1.0:
            SX_[oSX+LMX] = 0.0
            KEY = 2
            prwpge(([KEY], 0), ([NP], 0), ([LPG], 0), _SX, _IX)
        KEY = 1
        prwpge(([KEY], 0), ([IPAGE], 0), ([LPG], 0), _SX, _IX)
    return IPLOC
