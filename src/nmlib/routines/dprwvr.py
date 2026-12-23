from .dreadp import dreadp
from .dwritp import dwritp
from .sopenm import sopenm

ZERO = 0.0
ONE = 1.0

def dprwvr(_KEY, _IPAGE, _LPG, _SX, _IX):
    """Subsidiary to DSPLP"""
    KEY = _KEY[0][_KEY[1]]
    IPAGE = _IPAGE[0][_IPAGE[1]]
    LPG = _LPG[0][_LPG[1]]
    FIRST = False
    IPAGEF = ISTART = IADDR = 0
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    IX_, oIX_ = _IX
    oIX = oIX_ - 1
    IPAGEF = int(SX_[oSX+3])
    ISTART = IX_[oIX+3] + 5
    FIRST = SX_[oSX+4] == ZERO
    if FIRST:
        sopenm(([IPAGEF], 0), _LPG)
        SX_[oSX+4] = ONE
    IADDR = 2*IPAGE - 1
    if not KEY == 1:
        if not KEY == 2:
            return
        dwritp(([IPAGEF], 0), (IX_, oIX+ISTART), (SX_, oSX+ISTART), _LPG, ([IADDR], 0))
        return
    dreadp(([IPAGEF], 0), (IX_, oIX+ISTART), (SX_, oSX+ISTART), _LPG, ([IADDR], 0))
    return
