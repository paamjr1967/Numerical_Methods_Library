def balbak(_NM, _N, _LOW, _IGH, _SCALE, _M, _Z):
    """Form the eigenvectors of a real general matrix from the eigenvectors of matrix output from BALANC."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    M = _M[0][_M[1]]
    I = J = K = II = 0
    S = 0.0
    SCALE_, oSCALE_ = _SCALE
    oSCALE = oSCALE_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    if M == 0:
        return
    if IGH != LOW:
        _r1 = range(LOW, IGH + 1)
        for I in _r1:
            S = SCALE_[oSCALE+I]
            for J in range(1, M + 1):
                Z_[oZ+I+J*s1Z] = Z_[oZ+I+J*s1Z]*S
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
                S = Z_[oZ+I+J*s1Z]
                Z_[oZ+I+J*s1Z] = Z_[oZ+K+J*s1Z]
                Z_[oZ+K+J*s1Z] = S
    return
