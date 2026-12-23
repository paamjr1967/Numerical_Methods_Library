from .._rt import sqrt
from .pythag import pythag

def csroot(_XR, _XI, _YR, _YI):
    """Compute the complex square root of a complex number."""
    XR = _XR[0][_XR[1]]
    XI = _XI[0][_XI[1]]
    YR_, oYR = _YR
    YI_, oYI = _YI
    S = TR = TI = 0.0
    TR = XR
    TI = XI
    S = sqrt(0.5*(pythag(([TR], 0), ([TI], 0)) + abs(TR)))
    if TR >= 0.0:
        YR_[oYR] = S
    if TI < 0.0:
        S = -S
    if TR <= 0.0:
        YI_[oYI] = S
    if TR < 0.0:
        YR_[oYR] = 0.5*(TI/YI_[oYI])
    if TR > 0.0:
        YI_[oYI] = 0.5*(TI/YR_[oYR])
    return
