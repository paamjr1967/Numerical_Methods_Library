def cbabk2(_NM, _N, _LOW, _IGH, _SCALE, _M, _ZR, _ZI):
    """Form the eigenvectors of a complex general matrix from the eigenvectors of matrix output from CBAL."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    M = _M[0][_M[1]]
    I = J = K = II = 0
    S = 0.0
    SCALE_, oSCALE_ = _SCALE
    oSCALE = oSCALE_ - 1
    ZR_, oZR_ = _ZR
    s1ZR = NM
    oZR = oZR_ - s1ZR - 1
    ZI_, oZI_ = _ZI
    s1ZI = NM
    oZI = oZI_ - s1ZI - 1
    if M == 0:
        return
    if IGH != LOW:
        _r1 = range(LOW, IGH + 1)
        for I in _r1:
            S = SCALE_[oSCALE+I]
            for J in range(1, M + 1):
                ZR_[oZR+I+J*s1ZR] = ZR_[oZR+I+J*s1ZR]*S
                ZI_[oZI+I+J*s1ZI] = ZI_[oZI+I+J*s1ZI]*S
        else: I = _r1.start + len(_r1)*_r1.step
    for II in range(1, N + 1):
        I = II
        if not (I >= LOW and I <= IGH):
            if I < LOW:
                I = LOW - II
            K = int(SCALE_[oSCALE+I])
            if K == I:
                continue
            for J in range(1, M + 1):
                S = ZR_[oZR+I+J*s1ZR]
                ZR_[oZR+I+J*s1ZR] = ZR_[oZR+K+J*s1ZR]
                ZR_[oZR+K+J*s1ZR] = S
                S = ZI_[oZI+I+J*s1ZI]
                ZI_[oZI+I+J*s1ZI] = ZI_[oZI+K+J*s1ZI]
                ZI_[oZI+K+J*s1ZI] = S
    return
