from .._rt import _io

def sopenm(_IPAGE, _LPAGE):
    """Subsidiary to SPLP"""
    IPAGE = _IPAGE[0][_IPAGE[1]]
    LPAGE = _LPAGE[0][_LPAGE[1]]
    IPAGEF = LPG = IOS = 0
    IPAGEF = IPAGE
    LPG = LPAGE
    _io.open(IPAGEF)
    return
