def dqcheb(_X, _FVAL, _CHEB12, _CHEB24):
    """This routine computes the CHEBYSHEV series expansion of degrees 12 and 24 of a function using A FAST FOURIER TRANSFORM METHOD F(X) = SUM(K=1,..,13) (CHEB12(K)*T(K-1,X)), F(X) = SUM(K=1,..,25) (CHEB24(K)*T(K-1,X)), Where T(K,X) is the CHEBYSHEV POLYNOMIAL OF DEGREE K."""
    ALAM = ALAM1 = ALAM2 = PART1 = PART2 = PART3 = 0.0
    I = J = 0
    X_, oX_ = _X
    oX = oX_ - 1
    FVAL_, oFVAL_ = _FVAL
    oFVAL = oFVAL_ - 1
    CHEB12_, oCHEB12_ = _CHEB12
    oCHEB12 = oCHEB12_ - 1
    CHEB24_, oCHEB24_ = _CHEB24
    oCHEB24 = oCHEB24_ - 1
    V = [0.0]*12
    for I in range(1, 13):
        J = 26 - I
        V[I-1] = FVAL_[oFVAL+I] - FVAL_[oFVAL+J]
        FVAL_[oFVAL+I] = FVAL_[oFVAL+I] + FVAL_[oFVAL+J]
    ALAM1 = V[0] - V[8]
    ALAM2 = X_[oX+6]*(V[2] - V[6] - V[10])
    CHEB12_[oCHEB12+4] = ALAM1 + ALAM2
    CHEB12_[oCHEB12+10] = ALAM1 - ALAM2
    ALAM1 = V[1] - V[7] - V[9]
    ALAM2 = V[3] - V[5] - V[11]
    ALAM = X_[oX+3]*ALAM1 + X_[oX+9]*ALAM2
    CHEB24_[oCHEB24+4] = CHEB12_[oCHEB12+4] + ALAM
    CHEB24_[oCHEB24+22] = CHEB12_[oCHEB12+4] - ALAM
    ALAM = X_[oX+9]*ALAM1 - X_[oX+3]*ALAM2
    CHEB24_[oCHEB24+10] = CHEB12_[oCHEB12+10] + ALAM
    CHEB24_[oCHEB24+16] = CHEB12_[oCHEB12+10] - ALAM
    PART1 = X_[oX+4]*V[4]
    PART2 = X_[oX+8]*V[8]
    PART3 = X_[oX+6]*V[6]
    ALAM1 = V[0] + PART1 + PART2
    ALAM2 = X_[oX+2]*V[2] + PART3 + X_[oX+10]*V[10]
    CHEB12_[oCHEB12+2] = ALAM1 + ALAM2
    CHEB12_[oCHEB12+12] = ALAM1 - ALAM2
    ALAM = X_[oX+1]*V[1] + X_[oX+3]*V[3] + X_[oX+5]*V[5] + X_[oX+7]*V[7] + X_[oX+9]*V[9] + X_[oX+11]*V[11]
    CHEB24_[oCHEB24+2] = CHEB12_[oCHEB12+2] + ALAM
    CHEB24_[oCHEB24+24] = CHEB12_[oCHEB12+2] - ALAM
    ALAM = X_[oX+11]*V[1] - X_[oX+9]*V[3] + X_[oX+7]*V[5] - X_[oX+5]*V[7] + X_[oX+3]*V[9] - X_[oX+1]*V[11]
    CHEB24_[oCHEB24+12] = CHEB12_[oCHEB12+12] + ALAM
    CHEB24_[oCHEB24+14] = CHEB12_[oCHEB12+12] - ALAM
    ALAM1 = V[0] - PART1 + PART2
    ALAM2 = X_[oX+10]*V[2] - PART3 + X_[oX+2]*V[10]
    CHEB12_[oCHEB12+6] = ALAM1 + ALAM2
    CHEB12_[oCHEB12+8] = ALAM1 - ALAM2
    ALAM = X_[oX+5]*V[1] - X_[oX+9]*V[3] - X_[oX+1]*V[5] - X_[oX+11]*V[7] + X_[oX+3]*V[9] + X_[oX+7]*V[11]
    CHEB24_[oCHEB24+6] = CHEB12_[oCHEB12+6] + ALAM
    CHEB24_[oCHEB24+20] = CHEB12_[oCHEB12+6] - ALAM
    ALAM = X_[oX+7]*V[1] - X_[oX+3]*V[3] - X_[oX+11]*V[5] + X_[oX+1]*V[7] - X_[oX+9]*V[9] - X_[oX+5]*V[11]
    CHEB24_[oCHEB24+8] = CHEB12_[oCHEB12+8] + ALAM
    CHEB24_[oCHEB24+18] = CHEB12_[oCHEB12+8] - ALAM
    for I in range(1, 7):
        J = 14 - I
        V[I-1] = FVAL_[oFVAL+I] - FVAL_[oFVAL+J]
        FVAL_[oFVAL+I] = FVAL_[oFVAL+I] + FVAL_[oFVAL+J]
    ALAM1 = V[0] + X_[oX+8]*V[4]
    ALAM2 = X_[oX+4]*V[2]
    CHEB12_[oCHEB12+3] = ALAM1 + ALAM2
    CHEB12_[oCHEB12+11] = ALAM1 - ALAM2
    CHEB12_[oCHEB12+7] = V[0] - V[4]
    ALAM = X_[oX+2]*V[1] + X_[oX+6]*V[3] + X_[oX+10]*V[5]
    CHEB24_[oCHEB24+3] = CHEB12_[oCHEB12+3] + ALAM
    CHEB24_[oCHEB24+23] = CHEB12_[oCHEB12+3] - ALAM
    ALAM = X_[oX+6]*(V[1] - V[3] - V[5])
    CHEB24_[oCHEB24+7] = CHEB12_[oCHEB12+7] + ALAM
    CHEB24_[oCHEB24+19] = CHEB12_[oCHEB12+7] - ALAM
    ALAM = X_[oX+10]*V[1] - X_[oX+6]*V[3] + X_[oX+2]*V[5]
    CHEB24_[oCHEB24+11] = CHEB12_[oCHEB12+11] + ALAM
    CHEB24_[oCHEB24+15] = CHEB12_[oCHEB12+11] - ALAM
    for I in range(1, 4):
        J = 8 - I
        V[I-1] = FVAL_[oFVAL+I] - FVAL_[oFVAL+J]
        FVAL_[oFVAL+I] = FVAL_[oFVAL+I] + FVAL_[oFVAL+J]
    CHEB12_[oCHEB12+5] = V[0] + X_[oX+8]*V[2]
    CHEB12_[oCHEB12+9] = FVAL_[oFVAL+1] - X_[oX+8]*FVAL_[oFVAL+3]
    ALAM = X_[oX+4]*V[1]
    CHEB24_[oCHEB24+5] = CHEB12_[oCHEB12+5] + ALAM
    CHEB24_[oCHEB24+21] = CHEB12_[oCHEB12+5] - ALAM
    ALAM = X_[oX+8]*FVAL_[oFVAL+2] - FVAL_[oFVAL+4]
    CHEB24_[oCHEB24+9] = CHEB12_[oCHEB12+9] + ALAM
    CHEB24_[oCHEB24+17] = CHEB12_[oCHEB12+9] - ALAM
    CHEB12_[oCHEB12+1] = FVAL_[oFVAL+1] + FVAL_[oFVAL+3]
    ALAM = FVAL_[oFVAL+2] + FVAL_[oFVAL+4]
    CHEB24_[oCHEB24+1] = CHEB12_[oCHEB12+1] + ALAM
    CHEB24_[oCHEB24+25] = CHEB12_[oCHEB12+1] - ALAM
    CHEB12_[oCHEB12+13] = V[0] - V[2]
    CHEB24_[oCHEB24+13] = CHEB12_[oCHEB12+13]
    ALAM = 0.16666666666666666
    for I in range(2, 13):
        CHEB12_[oCHEB12+I] = CHEB12_[oCHEB12+I]*ALAM
    ALAM = 0.5*ALAM
    CHEB12_[oCHEB12+1] = CHEB12_[oCHEB12+1]*ALAM
    CHEB12_[oCHEB12+13] = CHEB12_[oCHEB12+13]*ALAM
    for I in range(2, 25):
        CHEB24_[oCHEB24+I] = CHEB24_[oCHEB24+I]*ALAM
    CHEB24_[oCHEB24+1] = 0.5*ALAM*CHEB24_[oCHEB24+1]
    CHEB24_[oCHEB24+25] = 0.5*ALAM*CHEB24_[oCHEB24+25]
    return
