from .dprwvr import dprwvr
from .xermsg import xermsg

def dprwpg(_KEY, _IPAGE, _LPG, _SX, _IX):
    """Subsidiary to DSPLP"""
    KEY = _KEY[0][_KEY[1]]
    IPAGE = _IPAGE[0][_IPAGE[1]]
    LPG = _LPG[0][_LPG[1]]
    SX_, oSX_ = _SX
    oSX = oSX_ - 1
    IX_, oIX_ = _IX
    oIX = oIX_ - 1
    if IPAGE < 1:
        xermsg((['SLATEC'], 0), (['DPRWPG'], 0), (['THE VALUE OF IPAGE (PAGE NUMBER) WAS NOT IN THE RANGE' + '1.LE.IPAGE.LE.MAXPGE.'], 0), ([55], 0), ([1], 0))
    if LPG <= 0:
        xermsg((['SLATEC'], 0), (['DPRWPG'], 0), (['THE VALUE OF LPG (PAGE LENGTH) WAS NONPOSITIVE.'], 0), ([55], 0), ([1], 0))
    if KEY == 1:
        dprwvr(_KEY, _IPAGE, _LPG, _SX, _IX)
    elif KEY == 2:
        dprwvr(_KEY, _IPAGE, _LPG, _SX, _IX)
    else:
        xermsg((['SLATEC'], 0), (['DPRWPG'], 0), (['THE VALUE OF KEY (READ-WRITE FLAG) WAS NOT 1 OR 2.'], 0), ([55], 0), ([1], 0))
    return
