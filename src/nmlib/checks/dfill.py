from .._rt import _imod

def dfill(_N, _V, _VAL):
    """Fill a vector with a value."""
    N = _N[0][_N[1]]
    VAL = _VAL[0][_VAL[1]]
    I = IS = NR = 0
    V_, oV_ = _V
    oV = oV_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            if N <= 0:
                return
            NR = _imod(N, 4)
            IS = 1
            _t2 = NR + 1
            if _t2 == 1:
                _p1 = 1
                continue
            if _t2 == 2:
                _p1 = 2
                continue
            if _t2 == 3:
                _p1 = 3
                continue
            if _t2 == 4:
                _p1 = 4
                continue
            _p1 = 4
        if _p1 == 4:
            IS = 4
            V_[oV+1] = VAL
            V_[oV+2] = VAL
            V_[oV+3] = VAL
            _p1 = 1
            continue
        if _p1 == 3:
            IS = 3
            V_[oV+1] = VAL
            V_[oV+2] = VAL
            _p1 = 1
            continue
        if _p1 == 2:
            IS = 2
            V_[oV+1] = VAL
            _p1 = 1
        if _p1 == 1:
            for I in range(IS, N + 1, 4):
                V_[oV+I] = VAL
                V_[oV+I+1] = VAL
                V_[oV+I+2] = VAL
                V_[oV+I+3] = VAL
            return
        break
