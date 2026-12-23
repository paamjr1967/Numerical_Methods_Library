from .._rt import _idiv, _imod
from .rfftf import rfftf

def sint(_N, _X, _WSAVE):
    """Compute the sine transform of a real, odd sequence."""
    N = _N[0][_N[1]]
    SQRT3 = XH = T1 = T2 = 0.0
    NP1 = NS2 = KW = K = KC = MODN = NF = I = 0
    X_, oX_ = _X
    oX = oX_ - 1
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            SQRT3 = 1.7320508075688772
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
            X_[oX+1] = X_[oX+1] + X_[oX+1]
            return
        if _p1 == 102:
            XH = SQRT3*(X_[oX+1] + X_[oX+2])
            X_[oX+2] = SQRT3*(X_[oX+1] - X_[oX+2])
            X_[oX+1] = XH
            return
        if _p1 == 103:
            NP1 = N + 1
            NS2 = _idiv(N, 2)
            WSAVE_[oWSAVE+1] = 0.0
            KW = NP1
            for K in range(1, NS2 + 1):
                KW = KW + 1
                KC = NP1 - K
                T1 = X_[oX+K] - X_[oX+KC]
                T2 = WSAVE_[oWSAVE+KW]*(X_[oX+K] + X_[oX+KC])
                WSAVE_[oWSAVE+K+1] = T1 + T2
                WSAVE_[oWSAVE+KC+1] = T2 - T1
            MODN = _imod(N, 2)
            if MODN != 0:
                WSAVE_[oWSAVE+NS2+2] = 4.0*X_[oX+NS2+1]
            NF = NP1 + NS2 + 1
            rfftf(([NP1], 0), _WSAVE, (WSAVE_, oWSAVE+NF))
            X_[oX+1] = 0.5*WSAVE_[oWSAVE+1]
            for I in range(3, N + 1, 2):
                X_[oX+I-1] = -WSAVE_[oWSAVE+I]
                X_[oX+I] = X_[oX+I-2] + WSAVE_[oWSAVE+I-1]
            if MODN != 0:
                return
            X_[oX+N] = -WSAVE_[oWSAVE+N+1]
            return
        break
