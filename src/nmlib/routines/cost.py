from .._rt import _idiv, _imod
from .rfftf import rfftf

def cost(_N, _X, _WSAVE):
    """Compute the cosine transform of a real, even sequence."""
    N = _N[0][_N[1]]
    NM1 = NP1 = NS2 = K = KC = MODN = I = 0
    X1H = X1P3 = TX2 = C1 = T1 = T2 = XIM2 = XI = 0.0
    X_, oX_ = _X
    oX = oX_ - 1
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            NM1 = N - 1
            NP1 = N + 1
            NS2 = _idiv(N, 2)
            _t2 = N - 2
            if _t2 < 0:
                _p1 = 106
                continue
            if _t2 == 0:
                _p1 = 101
                continue
            _p1 = 102
            continue
        if _p1 == 101:
            X1H = X_[oX+1] + X_[oX+2]
            X_[oX+2] = X_[oX+1] - X_[oX+2]
            X_[oX+1] = X1H
            return
        if _p1 == 102:
            if not N > 3:
                X1P3 = X_[oX+1] + X_[oX+3]
                TX2 = X_[oX+2] + X_[oX+2]
                X_[oX+2] = X_[oX+1] - X_[oX+3]
                X_[oX+1] = X1P3 + TX2
                X_[oX+3] = X1P3 - TX2
                return
            C1 = X_[oX+1] - X_[oX+N]
            X_[oX+1] = X_[oX+1] + X_[oX+N]
            for K in range(2, NS2 + 1):
                KC = NP1 - K
                T1 = X_[oX+K] + X_[oX+KC]
                T2 = X_[oX+K] - X_[oX+KC]
                C1 = C1 + WSAVE_[oWSAVE+KC]*T2
                T2 = WSAVE_[oWSAVE+K]*T2
                X_[oX+K] = T1 - T2
                X_[oX+KC] = T1 + T2
            MODN = _imod(N, 2)
            if MODN != 0:
                X_[oX+NS2+1] = X_[oX+NS2+1] + X_[oX+NS2+1]
            rfftf(([NM1], 0), _X, (WSAVE_, oWSAVE+N+1))
            XIM2 = X_[oX+2]
            X_[oX+2] = C1
            for I in range(4, N + 1, 2):
                XI = X_[oX+I]
                X_[oX+I] = X_[oX+I-2] - X_[oX+I-1]
                X_[oX+I-1] = XIM2
                XIM2 = XI
            if MODN != 0:
                X_[oX+N] = XIM2
            _p1 = 106
        if _p1 == 106:
            return
        break
