from .._rt import _common

C_SPLPCM = _common('SPLPCM', 20)

def chksng(_MBDCND, _NBDCND, _ALPHA, _BETA, _GAMA, _XNU, _COFX, _COFY, _SINGLR):
    """Subsidiary to SEPELI"""
    MBDCND = _MBDCND[0][_MBDCND[1]]
    NBDCND = _NBDCND[0][_NBDCND[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    BETA = _BETA[0][_BETA[1]]
    GAMA = _GAMA[0][_GAMA[1]]
    XNU = _XNU[0][_XNU[1]]
    SINGLR_, oSINGLR = _SINGLR
    XI_ = [0.0]
    AI_ = [0.0]
    BI_ = [0.0]
    CI_ = [0.0]
    YJ_ = [0.0]
    DJ_ = [0.0]
    EJ_ = [0.0]
    FJ_ = [0.0]
    I = J = 0
    SINGLR_[oSINGLR] = False
    if MBDCND != 0 and MBDCND != 3 or NBDCND != 0 and NBDCND != 3:
        return
    if MBDCND == 3:
        if ALPHA != 0.0 or BETA != 0.0:
            return
    if NBDCND == 3:
        if GAMA != 0.0 or XNU != 0.0:
            return
    for I in range(C_SPLPCM[10], C_SPLPCM[11] + 1):
        XI_[0] = C_SPLPCM[4] + (I - 1)*C_SPLPCM[14]
        _COFX((XI_, 0), (AI_, 0), (BI_, 0), (CI_, 0))
        if CI_[0] != 0.0:
            return
    for J in range(C_SPLPCM[12], C_SPLPCM[13] + 1):
        YJ_[0] = C_SPLPCM[6] + (J - 1)*C_SPLPCM[15]
        _COFY((YJ_, 0), (DJ_, 0), (EJ_, 0), (FJ_, 0))
        if FJ_[0] != 0.0:
            return
    SINGLR_[oSINGLR] = True
    return
