from .._rt import _idiv, _imod
from .rfftf import rfftf

def ezfftf(_N, _R, _AZERO, _A, _B, _WSAVE):
    """Compute a simplified real, periodic, fast Fourier forward transform."""
    N = _N[0][_N[1]]
    AZERO_, oAZERO = _AZERO
    I = NS2 = NS2M = 0
    CF = CFM = 0.0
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
            AZERO_[oAZERO] = R_[oR+1]
            return
        if _p1 == 102:
            AZERO_[oAZERO] = 0.5*(R_[oR+1] + R_[oR+2])
            A_[oA+1] = 0.5*(R_[oR+1] - R_[oR+2])
            return
        if _p1 == 103:
            for I in range(1, N + 1):
                WSAVE_[oWSAVE+I] = R_[oR+I]
            rfftf(_N, _WSAVE, (WSAVE_, oWSAVE+N+1))
            CF = 2.0/N
            CFM = -CF
            AZERO_[oAZERO] = 0.5*CF*WSAVE_[oWSAVE+1]
            NS2 = _idiv(N + 1, 2)
            NS2M = NS2 - 1
            for I in range(1, NS2M + 1):
                A_[oA+I] = CF*WSAVE_[oWSAVE+2*I]
                B_[oB+I] = CFM*WSAVE_[oWSAVE+2*I+1]
            if _imod(N, 2) == 0:
                A_[oA+NS2] = 0.5*CF*WSAVE_[oWSAVE+N]
            return
        break
