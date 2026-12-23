from .bsplvn import bsplvn
from .sdot import sdot

def cv(_XVAL, _NDATA, _NCONST, _NORD, _NBKPT, _BKPT, _W):
    """Evaluate the variance function of the curve obtained by the constrained B-spline fitting subprogram FC."""
    CV = 0.0
    XVAL = _XVAL[0][_XVAL[1]]
    NDATA = _NDATA[0][_NDATA[1]]
    NCONST = _NCONST[0][_NCONST[1]]
    NORD = _NORD[0][_NORD[1]]
    NBKPT = _NBKPT[0][_NBKPT[1]]
    ZERO = 0.0
    MDG = MDW = IS = LAST = ILEFT = IP = N = I = 0
    BKPT_, oBKPT_ = _BKPT
    oBKPT = oBKPT_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    V = [0.0]*40
    ZERO = 0.0
    MDG = NBKPT - NORD + 3
    MDW = NBKPT - NORD + 1 + NCONST
    IS = MDG*(NORD + 1) + 2*max(NDATA, NBKPT) + NBKPT + NORD*NORD
    LAST = NBKPT - NORD + 1
    ILEFT = NORD
    while True:
        if not (XVAL >= BKPT_[oBKPT+ILEFT+1] and ILEFT < LAST - 1):
            bsplvn(_BKPT, _NORD, ([1], 0), _XVAL, ([ILEFT], 0), (V, NORD))
            ILEFT = ILEFT - NORD + 1
            IP = MDW*(ILEFT - 1) + ILEFT + IS
            N = NBKPT - NORD
            for I in range(1, NORD + 1):
                V[I-1] = sdot(_NORD, (W_, oW+IP), ([1], 0), (V, NORD), ([1], 0))
                IP = IP + MDW
            CV = max(sdot(_NORD, (V, 0), ([1], 0), (V, NORD), ([1], 0)), ZERO)
            CV = CV/max(NDATA - N, 1)
            return CV
        ILEFT = ILEFT + 1
        continue
    return CV
