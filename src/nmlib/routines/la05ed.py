from .._rt import _common

C_LA05DD = _common('LA05DD', 7)

def la05ed(_A, _IRN, _IP, _N, _IW, _IA, _REALS):
    """Subsidiary to DSPLP"""
    N = _N[0][_N[1]]
    IA = _IA[0][_IA[1]]
    REALS = _REALS[0][_REALS[1]]
    J = NZ = K = KN = IPI = KL = 0
    A_, oA_ = _A
    oA = oA_ - 1
    IRN_, oIRN_ = _IRN
    oIRN = oIRN_ - 1
    IP_, oIP_ = _IP
    oIP = oIP_ - 1
    IW_, oIW_ = _IW
    oIW = oIW_ - 1
    C_LA05DD[4] = C_LA05DD[4] + 1
    _r1 = range(1, N + 1)
    for J in _r1:
        NZ = IW_[oIW+J]
        if not NZ <= 0:
            K = IP_[oIP+J] + NZ - 1
            IW_[oIW+J] = IRN_[oIRN+K]
            IRN_[oIRN+K] = -J
    else: J = _r1.start + len(_r1)*_r1.step
    KN = 0
    IPI = 0
    KL = C_LA05DD[6]
    if REALS:
        KL = C_LA05DD[5]
    _r2 = range(1, KL + 1)
    for K in _r2:
        if IRN_[oIRN+K] != 0:
            KN = KN + 1
            if REALS:
                A_[oA+KN] = A_[oA+K]
            if not IRN_[oIRN+K] >= 0:
                J = -IRN_[oIRN+K]
                IRN_[oIRN+K] = IW_[oIW+J]
                IP_[oIP+J] = IPI + 1
                IW_[oIW+J] = KN - IPI
                IPI = KN
            IRN_[oIRN+KN] = IRN_[oIRN+K]
    else: K = _r2.start + len(_r2)*_r2.step
    if REALS:
        C_LA05DD[5] = KN
    if not REALS:
        C_LA05DD[6] = KN
    return
