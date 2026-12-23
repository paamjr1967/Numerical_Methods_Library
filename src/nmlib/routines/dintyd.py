from .._rt import _common, _pow

C_DDEBD1 = _common('DDEBD1', 251)

def dintyd(_T, _K, _YH, _NYH, _DKY, _IFLAG):
    """Subsidiary to DDEBDF"""
    T = _T[0][_T[1]]
    K = _K[0][_K[1]]
    NYH = _NYH[0][_NYH[1]]
    IFLAG_, oIFLAG = _IFLAG
    I = IC = J = JB = JB2 = JJ = JJ1 = JP1 = 0
    C = R = S = TP = 0.0
    YH_, oYH_ = _YH
    s1YH = NYH
    oYH = oYH_ - s1YH - 1
    DKY_, oDKY_ = _DKY
    oDKY = oDKY_ - 1
    IFLAG_[oIFLAG] = 0
    if K < 0 or K > C_DDEBD1[246]:
        IFLAG_[oIFLAG] = -1
        return
    TP = C_DDEBD1[216] - C_DDEBD1[215]*(1.0 + 100.0*C_DDEBD1[217])
    if not (T - TP)*(T - C_DDEBD1[216]) <= 0.0:
        IFLAG_[oIFLAG] = -2
        return
    S = (T - C_DDEBD1[216])/C_DDEBD1[212]
    IC = 1
    if K != 0:
        JJ1 = C_DDEBD1[241] - K
        for JJ in range(JJ1, C_DDEBD1[246] + 1):
            IC = IC*JJ
    C = float(IC)
    for I in range(1, C_DDEBD1[245] + 1):
        DKY_[oDKY+I] = C*YH_[oYH+I+C_DDEBD1[241]*s1YH]
    if K != C_DDEBD1[246]:
        JB2 = C_DDEBD1[246] - K
        for JB in range(1, JB2 + 1):
            J = C_DDEBD1[246] - JB
            JP1 = J + 1
            IC = 1
            if K != 0:
                JJ1 = JP1 - K
                for JJ in range(JJ1, J + 1):
                    IC = IC*JJ
            C = float(IC)
            for I in range(1, C_DDEBD1[245] + 1):
                DKY_[oDKY+I] = C*YH_[oYH+I+JP1*s1YH] + S*DKY_[oDKY+I]
        if K == 0:
            return
    R = _pow(C_DDEBD1[212], -K)
    for I in range(1, C_DDEBD1[245] + 1):
        DKY_[oDKY+I] = R*DKY_[oDKY+I]
    return
