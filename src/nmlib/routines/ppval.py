from .intrv import intrv
from .xermsg import xermsg

def ppval(_LDC, _C, _XI, _LXI, _K, _IDERIV, _X, _INPPV):
    """Calculate the value of the IDERIV-th derivative of the B-spline from the PP-representation."""
    PPVAL = 0.0
    LDC = _LDC[0][_LDC[1]]
    LXI = _LXI[0][_LXI[1]]
    K = _K[0][_K[1]]
    IDERIV = _IDERIV[0][_IDERIV[1]]
    X = _X[0][_X[1]]
    INPPV_, oINPPV = _INPPV
    I_ = [0]
    NDUMMY_ = [0]
    J = 0
    DX = FLTK = 0.0
    C_, oC_ = _C
    s1C = LDC
    oC = oC_ - s1C - 1
    XI_, oXI_ = _XI
    oXI = oXI_ - 1
    PPVAL = 0.0
    if K < 1:
        xermsg((['SLATEC'], 0), (['PPVAL'], 0), (['K DOES NOT SATISFY K.GE.1'], 0), ([2], 0), ([1], 0))
        return PPVAL
    if LDC < K:
        xermsg((['SLATEC'], 0), (['PPVAL'], 0), (['LDC DOES NOT SATISFY LDC.GE.K'], 0), ([2], 0), ([1], 0))
        return PPVAL
    if LXI < 1:
        xermsg((['SLATEC'], 0), (['PPVAL'], 0), (['LXI DOES NOT SATISFY LXI.GE.1'], 0), ([2], 0), ([1], 0))
        return PPVAL
    if IDERIV < 0 or IDERIV >= K:
        xermsg((['SLATEC'], 0), (['PPVAL'], 0), (['IDERIV DOES NOT SATISFY 0.LE.IDERIV.LT.K'], 0), ([2], 0), ([1], 0))
        return PPVAL
    I_[0] = K - IDERIV
    FLTK = float(I_[0])
    intrv(_XI, _LXI, _X, _INPPV, (I_, 0), (NDUMMY_, 0))
    DX = X - XI_[oXI+I_[0]]
    J = K
    while True:
        PPVAL = PPVAL/FLTK*DX + C_[oC+J+I_[0]*s1C]
        J = J - 1
        FLTK = FLTK - 1.0
        if FLTK > 0.0:
            continue
        break
    return PPVAL
