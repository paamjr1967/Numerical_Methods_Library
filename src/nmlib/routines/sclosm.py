from .._rt import _io

def sclosm(_IPAGE):
    """Subsidiary to SPLP"""
    IPAGE = _IPAGE[0][_IPAGE[1]]
    IPAGEF = IOS = 0
    IPAGEF = IPAGE
    _io.close(IPAGEF)
    return
