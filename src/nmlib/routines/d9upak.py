from .._rt import _sign

def d9upak(_X, _Y, _N):
    """Unpack a floating point number X so that X = Y*2**N."""
    X = _X[0][_X[1]]
    Y_, oY = _Y
    N_, oN = _N
    ABSX = 0.0
    ABSX = abs(X)
    N_[oN] = 0
    if X == 0.0:
        Y_[oY] = _sign(ABSX, X)
        return
    while True:
        if not ABSX >= 0.5:
            N_[oN] = N_[oN] - 1
            ABSX = ABSX*2.0
            continue
        break
    while True:
        if ABSX < 1.0:
            Y_[oY] = _sign(ABSX, X)
            return
        N_[oN] = N_[oN] + 1
        ABSX = ABSX*0.5
        continue
