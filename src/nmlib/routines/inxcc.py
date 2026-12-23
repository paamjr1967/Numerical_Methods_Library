from .._rt import _common, _ipow

C_CCBLK = _common('CCBLK', 7)

def inxcc(_I, _IR, _IDXC, _NC):
    """Subsidiary to CBLKTR"""
    I = _I[0][_I[1]]
    IR = _IR[0][_IR[1]]
    IDXC_, oIDXC = _IDXC
    NC_, oNC = _NC
    _p1 = 0
    while True:
        if _p1 == 0:
            NC_[oNC] = _ipow(2, IR)
            IDXC_[oIDXC] = I
            _t2 = IDXC_[oIDXC] + NC_[oNC] - 1 - C_CCBLK[4]
            if _t2 <= 0:
                _p1 = 102
                continue
            _p1 = 101
            continue
        if _p1 == 101:
            NC_[oNC] = 0
            _p1 = 102
        if _p1 == 102:
            return
        break
