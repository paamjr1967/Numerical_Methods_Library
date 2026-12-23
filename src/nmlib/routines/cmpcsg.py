from .._rt import _idiv, cos
from .pimach import pimach

def cmpcsg(_N, _IJUMP, _FNUM, _FDEN, _A):
    """Subsidiary to CMGNBN"""
    N = _N[0][_N[1]]
    IJUMP = _IJUMP[0][_IJUMP[1]]
    FNUM = _FNUM[0][_FNUM[1]]
    FDEN = _FDEN[0][_FDEN[1]]
    PI = DUM = Y = X = PIBYN = 0.0
    NP1 = I = K3 = K4 = K = K1 = K5 = K2 = 0
    A_, oA_ = _A
    oA = oA_ - 1
    PI = pimach(([DUM], 0))
    if N == 0:
        return
    if IJUMP == 1:
        NP1 = N + 1
        Y = PI/(N + FDEN)
        for I in range(1, N + 1):
            X = NP1 - I - FNUM
            A_[oA+I] = complex(2.0*cos(X*Y), 0.0)
        return
    K3 = _idiv(N, IJUMP) + 1
    K4 = K3 - 1
    PIBYN = PI/(N + IJUMP)
    for K in range(1, IJUMP + 1):
        K1 = (K - 1)*K3
        K5 = (K - 1)*K4
        for I in range(1, K4 + 1):
            X = float(K1 + I)
            K2 = K5 + I
            A_[oA+K2] = complex(-(2.0*cos(X*PIBYN)), 0.0)
    return
