from .._rt import sqrt

def zabs(_ZR, _ZI):
    """Subsidiary to ZBESH, ZBESI, ZBESJ, ZBESK, ZBESY, ZAIRY and ZBIRY"""
    ZABS = 0.0
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    U = V = Q = S = 0.0
    U = abs(ZR)
    V = abs(ZI)
    S = U + V
    S = S*1.0
    if S == 0.0:
        ZABS = 0.0
        return ZABS
    if U > V:
        Q = V/U
        ZABS = U*sqrt(1.0 + Q*Q)
        return ZABS
    Q = U/V
    ZABS = V*sqrt(1.0 + Q*Q)
    return ZABS
