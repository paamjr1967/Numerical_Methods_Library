from .._rt import _idiv, _imod
from .rfftb import rfftb

def ezfftb(_N, _R, _AZERO, _A, _B, _WSAVE):
    """A simplified real, periodic, backward fast Fourier transform."""
    N = _N[0][_N[1]]
    AZERO = _AZERO[0][_AZERO[1]]
    NS2 = I = 0
    R_, oR_ = _R
    oR = oR_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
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
            R_[oR+1] = AZERO
            return
        if _p1 == 102:
            R_[oR+1] = AZERO + A_[oA+1]
            R_[oR+2] = AZERO - A_[oA+1]
            return
        if _p1 == 103:
            NS2 = _idiv(N - 1, 2)
            for I in range(1, NS2 + 1):
                R_[oR+2*I] = 0.5*A_[oA+I]
                R_[oR+2*I+1] = -(0.5*B_[oB+I])
            R_[oR+1] = AZERO
            if _imod(N, 2) == 0:
                R_[oR+N] = A_[oA+NS2+1]
            rfftb(_N, _R, (WSAVE_, oWSAVE+N+1))
            return
        break
