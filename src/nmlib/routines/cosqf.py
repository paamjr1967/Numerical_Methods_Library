from .cosqf1 import cosqf1

def cosqf(_N, _X, _WSAVE):
    """Compute the forward cosine transform with odd wave numbers."""
    N = _N[0][_N[1]]
    SQRT2 = TSQX = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            SQRT2 = 1.4142135623730951
            _t2 = N - 2
            if _t2 < 0:
                _p1 = 102
                continue
            if _t2 == 0:
                _p1 = 101
                continue
            _p1 = 103
            continue
        if _p1 == 101:
            TSQX = SQRT2*X_[oX+2]
            X_[oX+2] = X_[oX+1] - TSQX
            X_[oX+1] = X_[oX+1] + TSQX
            _p1 = 102
        if _p1 == 102:
            return
        if _p1 == 103:
            cosqf1(_N, _X, _WSAVE, (WSAVE_, oWSAVE+N+1))
            return
        break
