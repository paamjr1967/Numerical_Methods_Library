from .dswap import dswap

def dwnlt3(_I, _IMAX, _M, _MDW, _IPIVOT, _H, _W):
    """Subsidiary to WNLIT"""
    I = _I[0][_I[1]]
    IMAX = _IMAX[0][_IMAX[1]]
    M = _M[0][_M[1]]
    MDW = _MDW[0][_MDW[1]]
    T = 0.0
    ITEMP = 0
    IPIVOT_, oIPIVOT_ = _IPIVOT
    oIPIVOT = oIPIVOT_ - 1
    H_, oH_ = _H
    oH = oH_ - 1
    W_, oW_ = _W
    s1W = MDW
    oW = oW_ - s1W - 1
    if IMAX != I:
        ITEMP = IPIVOT_[oIPIVOT+I]
        IPIVOT_[oIPIVOT+I] = IPIVOT_[oIPIVOT+IMAX]
        IPIVOT_[oIPIVOT+IMAX] = ITEMP
        dswap(_M, (W_, oW+IMAX*s1W+1), ([1], 0), (W_, oW+I*s1W+1), ([1], 0))
        T = H_[oH+IMAX]
        H_[oH+IMAX] = H_[oH+I]
        H_[oH+I] = T
    return
