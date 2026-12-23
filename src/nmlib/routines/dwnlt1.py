from .idamax import idamax

def dwnlt1(_I, _LEND, _MEND, _IR, _MDW, _RECALC, _IMAX, _HBAR, _H, _SCALE, _W):
    """Subsidiary to WNLIT"""
    I = _I[0][_I[1]]
    LEND = _LEND[0][_LEND[1]]
    MEND = _MEND[0][_MEND[1]]
    IR = _IR[0][_IR[1]]
    MDW = _MDW[0][_MDW[1]]
    RECALC_, oRECALC = _RECALC
    IMAX_, oIMAX = _IMAX
    HBAR_, oHBAR = _HBAR
    J = K = 0
    H_, oH_ = _H
    oH = oH_ - 1
    SCALE_, oSCALE_ = _SCALE
    oSCALE = oSCALE_ - 1
    W_, oW_ = _W
    s1W = MDW
    oW = oW_ - s1W - 1
    if IR != 1 and not RECALC_[oRECALC]:
        for J in range(I, LEND + 1):
            H_[oH+J] = H_[oH+J] - SCALE_[oSCALE+IR-1]*W_[oW+IR+J*s1W-1]**2
        IMAX_[oIMAX] = idamax(([LEND - I + 1], 0), (H_, oH+I), ([1], 0)) + I - 1
        RECALC_[oRECALC] = HBAR_[oHBAR] + 0.001*H_[oH+IMAX_[oIMAX]] == HBAR_[oHBAR]
    if RECALC_[oRECALC]:
        for J in range(I, LEND + 1):
            H_[oH+J] = 0.0
            for K in range(IR, MEND + 1):
                H_[oH+J] = H_[oH+J] + SCALE_[oSCALE+K]*W_[oW+K+J*s1W]**2
        IMAX_[oIMAX] = idamax(([LEND - I + 1], 0), (H_, oH+I), ([1], 0)) + I - 1
        HBAR_[oHBAR] = H_[oH+IMAX_[oIMAX]]
    return
