def elmhes(_NM, _N, _LOW, _IGH, _A, _INT):
    """Reduce a real general matrix to upper Hessenberg form using stabilized elementary similarity transformations."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    I = J = M = LA = KP1 = MM1 = MP1 = 0
    X = Y = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    INT_, oINT_ = _INT
    oINT = oINT_ - 1
    LA = IGH - 1
    KP1 = LOW + 1
    if LA < KP1:
        return
    for M in range(KP1, LA + 1):
        MM1 = M - 1
        X = 0.0
        I = M
        for J in range(M, IGH + 1):
            if not abs(A_[oA+J+MM1*s1A]) <= abs(X):
                X = A_[oA+J+MM1*s1A]
                I = J
        INT_[oINT+M] = I
        if I != M:
            for J in range(MM1, N + 1):
                Y = A_[oA+I+J*s1A]
                A_[oA+I+J*s1A] = A_[oA+M+J*s1A]
                A_[oA+M+J*s1A] = Y
            for J in range(1, IGH + 1):
                Y = A_[oA+J+I*s1A]
                A_[oA+J+I*s1A] = A_[oA+J+M*s1A]
                A_[oA+J+M*s1A] = Y
        if X != 0.0:
            MP1 = M + 1
            _r1 = range(MP1, IGH + 1)
            for I in _r1:
                Y = A_[oA+I+MM1*s1A]
                if Y != 0.0:
                    Y = Y/X
                    A_[oA+I+MM1*s1A] = Y
                    for J in range(M, N + 1):
                        A_[oA+I+J*s1A] = A_[oA+I+J*s1A] - Y*A_[oA+M+J*s1A]
                    for J in range(1, IGH + 1):
                        A_[oA+J+M*s1A] = A_[oA+J+M*s1A] + Y*A_[oA+J+I*s1A]
            else: I = _r1.start + len(_r1)*_r1.step
    return
