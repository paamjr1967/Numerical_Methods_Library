from .._rt import _common, _idiv, _ipow

C_CBLKT = _common('CBLKT', 7)

def indxb(_I, _IR, _IDX, _IDP):
    """Subsidiary to BLKTRI"""
    I = _I[0][_I[1]]
    IR = _IR[0][_IR[1]]
    IDX_, oIDX = _IDX
    IDP_, oIDP = _IDP
    IZH = ID = IPL = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IDX_[oIDX] = I
            IDP_[oIDP] = 0
            _t2 = IR
            if _t2 < 0:
                _p1 = 107
                continue
            if _t2 == 0:
                _p1 = 101
                continue
            _p1 = 103
            continue
        if _p1 == 101:
            _t3 = I - C_CBLKT[4]
            if _t3 <= 0:
                _p1 = 102
                continue
            _p1 = 107
            continue
        if _p1 == 102:
            IDX_[oIDX] = I
            IDP_[oIDP] = 1
            return
        if _p1 == 103:
            IZH = _ipow(2, IR)
            ID = I - IZH - IZH
            IDX_[oIDX] = ID + ID + (IR - 1)*C_CBLKT[6] + IR + _idiv(C_CBLKT[6] - I, IZH) + 4
            IPL = IZH - 1
            IDP_[oIDP] = IZH + IZH - 1
            _t4 = I - IPL - C_CBLKT[4]
            if _t4 <= 0:
                _p1 = 105
                continue
            _p1 = 104
            continue
        if _p1 == 104:
            IDP_[oIDP] = 0
            return
        if _p1 == 105:
            _t5 = I + IPL - C_CBLKT[4]
            if _t5 <= 0:
                _p1 = 107
                continue
            _p1 = 106
            continue
        if _p1 == 106:
            IDP_[oIDP] = C_CBLKT[4] + IPL - I + 1
            _p1 = 107
        if _p1 == 107:
            return
        break
