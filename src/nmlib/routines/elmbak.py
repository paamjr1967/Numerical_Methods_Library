def elmbak(_NM, _LOW, _IGH, _A, _INT, _M, _Z):
    """Form the eigenvectors of a real general matrix from the eigenvectors of the upper Hessenberg matrix output from ELMHES."""
    NM = _NM[0][_NM[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    M = _M[0][_M[1]]
    I = J = LA = MM = MP = KP1 = MP1 = 0
    X = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    INT_, oINT_ = _INT
    oINT = oINT_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    if M == 0:
        return
    LA = IGH - 1
    KP1 = LOW + 1
    if LA < KP1:
        return
    for MM in range(KP1, LA + 1):
        MP = LOW + IGH - MM
        MP1 = MP + 1
        _r1 = range(MP1, IGH + 1)
        for I in _r1:
            X = A_[oA+I+(MP - 1)*s1A]
            if X != 0.0:
                for J in range(1, M + 1):
                    Z_[oZ+I+J*s1Z] = Z_[oZ+I+J*s1Z] + X*Z_[oZ+MP+J*s1Z]
        else: I = _r1.start + len(_r1)*_r1.step
        I = INT_[oINT+MP]
        if I != MP:
            for J in range(1, M + 1):
                X = Z_[oZ+I+J*s1Z]
                Z_[oZ+I+J*s1Z] = Z_[oZ+MP+J*s1Z]
                Z_[oZ+MP+J*s1Z] = X
    return
