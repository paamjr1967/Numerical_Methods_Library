from .._rt import _io

def dwritp(_IPAGE, _LIST, _RLIST, _LPAGE, _IREC):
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
    _io.write(IPAGEF, None, [*[_x for I_i in range(1, LPG + 1) for _x in [LIST_[oLIST+I_i]]]], rec=IRECN)
    _io.write(IPAGEF, None, [*[_x for I_i in range(1, LPG + 1) for _x in [RLIST_[oRLIST+I_i]]]], rec=IRECN + 1)
    return
