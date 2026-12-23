from .xermsg import xermsg

ZERO = 0.0

def dchfdv(_X1, _X2, _F1, _F2, _D1, _D2, _NE, _XE, _FE, _DE, _NEXT, _IERR):
    """Evaluate a cubic polynomial given in Hermite form and its first derivative at an array of points.  While designed for use by DPCHFD, it may be useful directly as an evaluator for a piecewise cubic Hermite function in applications, such as graphing, where the interval is known in advance. If only function values are required, use DCHFEV instead."""
    X1 = _X1[0][_X1[1]]
    X2 = _X2[0][_X2[1]]
    F1 = _F1[0][_F1[1]]
    F2 = _F2[0][_F2[1]]
    D1 = _D1[0][_D1[1]]
    D2 = _D2[0][_D2[1]]
    NE = _NE[0][_NE[1]]
    IERR_, oIERR = _IERR
    I = 0
    C2 = C2T2 = C3 = C3T3 = DEL1 = DEL2 = DELTA = H = X = XMI = XMA = 0.0
    XE_, oXE_ = _XE
    oXE = oXE_ - 1
    FE_, oFE_ = _FE
    oFE = oFE_ - 1
    DE_, oDE_ = _DE
    oDE = oDE_ - 1
    NEXT_, oNEXT_ = _NEXT
    oNEXT = oNEXT_ - 1
    if NE < 1:
        IERR_[oIERR] = -1
        xermsg((['SLATEC'], 0), (['DCHFDV'], 0), (['NUMBER OF EVALUATION POINTS LESS THAN ONE'], 0), _IERR, ([1], 0))
        return
    H = X2 - X1
    if H == ZERO:
        IERR_[oIERR] = -2
        xermsg((['SLATEC'], 0), (['DCHFDV'], 0), (['INTERVAL ENDPOINTS EQUAL'], 0), _IERR, ([1], 0))
        return
    IERR_[oIERR] = 0
    NEXT_[oNEXT+1] = 0
    NEXT_[oNEXT+2] = 0
    XMI = min(ZERO, H)
    XMA = max(ZERO, H)
    DELTA = (F2 - F1)/H
    DEL1 = (D1 - DELTA)/H
    DEL2 = (D2 - DELTA)/H
    C2 = -(DEL1 + DEL1 + DEL2)
    C2T2 = C2 + C2
    C3 = (DEL1 + DEL2)/H
    C3T3 = C3 + C3 + C3
    for I in range(1, NE + 1):
        X = XE_[oXE+I] - X1
        FE_[oFE+I] = F1 + X*(D1 + X*(C2 + X*C3))
        DE_[oDE+I] = D1 + X*(C2T2 + X*C3T3)
        if X < XMI:
            NEXT_[oNEXT+1] = NEXT_[oNEXT+1] + 1
        if X > XMA:
            NEXT_[oNEXT+2] = NEXT_[oNEXT+2] + 1
    return
