from .._rt import _pad
from .xermsg import xermsg

def hpperm(_HX, _N, _IPERM, _WORK, _IER):
    """Rearrange a given array according to a prescribed permutation vector."""
    N = _N[0][_N[1]]
    WORK_, oWORK = _WORK
    IER_, oIER = _IER
    I = INDX = INDX0 = ISTRT = 0
    HX_, oHX_ = _HX
    oHX = oHX_ - 1
    IPERM_, oIPERM_ = _IPERM
    oIPERM = oIPERM_ - 1
    IER_[oIER] = 0
    if N < 1:
        IER_[oIER] = 1
        xermsg((['SLATEC'], 0), (['HPPERM'], 0), (['The number of values to be rearranged, N, is not positive.'], 0), _IER, ([1], 0))
        return
    if len(WORK_[oWORK]) < len(HX_[oHX+1]):
        IER_[oIER] = 2
        xermsg((['SLATEC'], 0), (['HPPERM'], 0), (['The length of the work variable, WORK, is too short.'], 0), _IER, ([1], 0))
        return
    for I in range(1, N + 1):
        INDX = abs(IPERM_[oIPERM+I])
        if INDX >= 1 and INDX <= N:
            if IPERM_[oIPERM+INDX] > 0:
                IPERM_[oIPERM+INDX] = -IPERM_[oIPERM+INDX]
                continue
        IER_[oIER] = 3
        xermsg((['SLATEC'], 0), (['HPPERM'], 0), (['The permutation vector, IPERM, is not valid.'], 0), _IER, ([1], 0))
        return
    for ISTRT in range(1, N + 1):
        if not IPERM_[oIPERM+ISTRT] > 0:
            INDX = ISTRT
            INDX0 = INDX
            WORK_[oWORK] = _pad(HX_[oHX+ISTRT], len(WORK_[oWORK]))
            while True:
                if not IPERM_[oIPERM+INDX] >= 0:
                    HX_[oHX+INDX] = _pad(HX_[oHX-IPERM_[oIPERM+INDX]], len(HX_[oHX+INDX]))
                    INDX0 = INDX
                    IPERM_[oIPERM+INDX] = -IPERM_[oIPERM+INDX]
                    INDX = IPERM_[oIPERM+INDX]
                    continue
                break
            HX_[oHX+INDX0] = _pad(WORK_[oWORK], len(HX_[oHX+INDX0]))
    return
