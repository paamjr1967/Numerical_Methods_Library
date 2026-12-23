from .xermsg import xermsg

def dpperm(_DX, _N, _IPERM, _IER):
    """Rearrange a given array according to a prescribed permutation vector."""
    N = _N[0][_N[1]]
    IER_, oIER = _IER
    I = INDX = INDX0 = ISTRT = 0
    DTEMP = 0.0
    DX_, oDX_ = _DX
    oDX = oDX_ - 1
    IPERM_, oIPERM_ = _IPERM
    oIPERM = oIPERM_ - 1
    IER_[oIER] = 0
    if N < 1:
        IER_[oIER] = 1
        xermsg((['SLATEC'], 0), (['DPPERM'], 0), (['The number of values to be rearranged, N, is not positive.'], 0), _IER, ([1], 0))
        return
    for I in range(1, N + 1):
        INDX = abs(IPERM_[oIPERM+I])
        if INDX >= 1 and INDX <= N:
            if IPERM_[oIPERM+INDX] > 0:
                IPERM_[oIPERM+INDX] = -IPERM_[oIPERM+INDX]
                continue
        IER_[oIER] = 2
        xermsg((['SLATEC'], 0), (['DPPERM'], 0), (['The permutation vector, IPERM, is not valid.'], 0), _IER, ([1], 0))
        return
    for ISTRT in range(1, N + 1):
        if not IPERM_[oIPERM+ISTRT] > 0:
            INDX = ISTRT
            INDX0 = INDX
            DTEMP = DX_[oDX+ISTRT]
            while True:
                if not IPERM_[oIPERM+INDX] >= 0:
                    DX_[oDX+INDX] = DX_[oDX-IPERM_[oIPERM+INDX]]
                    INDX0 = INDX
                    IPERM_[oIPERM+INDX] = -IPERM_[oIPERM+INDX]
                    INDX = IPERM_[oIPERM+INDX]
                    continue
                break
            DX_[oDX+INDX0] = DTEMP
    return
