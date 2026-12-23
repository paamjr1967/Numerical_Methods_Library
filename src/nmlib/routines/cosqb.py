from .cosqb1 import cosqb1

def cosqb(_N, _X, _WSAVE):
    """Compute the unnormalized inverse cosine transform."""
    N = _N[0][_N[1]]
    TSQRT2 = X1 = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            TSQRT2 = 2.8284271247461903
            _t2 = N - 2
            if _t2 < 0:
                _p1 = 101
                continue
            if _t2 == 0:
                _p1 = 102
                continue
            _p1 = 103
            continue
        if _p1 == 101:
            X_[oX+1] = 4.0*X_[oX+1]
            return
        if _p1 == 102:
            X1 = 4.0*(X_[oX+1] + X_[oX+2])
            X_[oX+2] = TSQRT2*(X_[oX+1] - X_[oX+2])
            X_[oX+1] = X1
            return
        if _p1 == 103:
            cosqb1(_N, _X, _WSAVE, (WSAVE_, oWSAVE+N+1))
            return
        break
