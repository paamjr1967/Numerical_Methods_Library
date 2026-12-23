from .._rt import _io

def dreadp(_IPAGE, _LIST, _RLIST, _LPAGE, _IREC):
    """Subsidiary to DSPLP"""
    IPAGE = _IPAGE[0][_IPAGE[1]]
    LPAGE = _LPAGE[0][_LPAGE[1]]
    IREC = _IREC[0][_IREC[1]]
    IPAGEF = LPG = IRECN = I = 0
    LIST_, oLIST_ = _LIST
    oLIST = oLIST_ - 1
    RLIST_, oRLIST_ = _RLIST
    oRLIST = oRLIST_ - 1
    IPAGEF = IPAGE
    LPG = LPAGE
    IRECN = IREC
    _rd1 = _io.read(IPAGEF, None, rec=IRECN)
    for I in range(1, LPG + 1):
        LIST_[oLIST+I] = _rd1.next('I')
    _rd2 = _io.read(IPAGEF, None, rec=IRECN + 1)
    for I in range(1, LPG + 1):
        RLIST_[oRLIST+I] = _rd2.next('D')
    return
