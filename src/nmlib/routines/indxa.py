from .._rt import _common, _ipow

C_CBLKT = _common('CBLKT', 7)

def indxa(_I, _IR, _IDXA, _NA):
    """Subsidiary to BLKTRI"""
    I = _I[0][_I[1]]
    IR = _IR[0][_IR[1]]
    IDXA_, oIDXA = _IDXA
    NA_, oNA = _NA
    _p1 = 0
    while True:
        if _p1 == 0:
            NA_[oNA] = _ipow(2, IR)
            IDXA_[oIDXA] = I - NA_[oNA] + 1
            _t2 = I - C_CBLKT[4]
            if _t2 <= 0:
                _p1 = 102
                continue
            _p1 = 101
            continue
        if _p1 == 101:
            NA_[oNA] = 0
            _p1 = 102
        if _p1 == 102:
            return
        break
