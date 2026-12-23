from .._rt import _common

C_SPL4 = _common('SPL4', 20)

def chksn4(_MBDCND, _NBDCND, _ALPHA, _BETA, _COFX, _SINGLR):
    """Subsidiary to SEPX4"""
    MBDCND = _MBDCND[0][_MBDCND[1]]
    NBDCND = _NBDCND[0][_NBDCND[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    BETA = _BETA[0][_BETA[1]]
    SINGLR_, oSINGLR = _SINGLR
    XI_ = [0.0]
    AI_ = [0.0]
    BI_ = [0.0]
    CI_ = [0.0]
    I = 0
    SINGLR_[oSINGLR] = False
    if MBDCND != 0 and MBDCND != 3 or NBDCND != 0 and NBDCND != 3:
        return
    if MBDCND == 3:
        if ALPHA != 0.0 or BETA != 0.0:
            return
    for I in range(C_SPL4[10], C_SPL4[11] + 1):
        XI_[0] = C_SPL4[4] + (I - 1)*C_SPL4[14]
        _COFX((XI_, 0), (AI_, 0), (BI_, 0), (CI_, 0))
        if CI_[0] != 0.0:
            return
    SINGLR_[oSINGLR] = True
    return
