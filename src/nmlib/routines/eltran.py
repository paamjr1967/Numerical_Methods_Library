def eltran(_NM, _N, _LOW, _IGH, _A, _INT, _Z):
    """Accumulates the stabilized elementary similarity transformations used in the reduction of a real general matrix to upper Hessenberg form by ELMHES."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    I = J = KL = MM = MP = MP1 = 0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    INT_, oINT_ = _INT
    oINT = oINT_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    _r1 = range(1, N + 1)
    for I in _r1:
        for J in range(1, N + 1):
            Z_[oZ+I+J*s1Z] = 0.0
        Z_[oZ+I+I*s1Z] = 1.0
    else: I = _r1.start + len(_r1)*_r1.step
    KL = IGH - LOW - 1
    if KL < 1:
        return
    for MM in range(1, KL + 1):
        MP = IGH - MM
        MP1 = MP + 1
        _r2 = range(MP1, IGH + 1)
        for I in _r2:
            Z_[oZ+I+MP*s1Z] = A_[oA+I+(MP - 1)*s1A]
        else: I = _r2.start + len(_r2)*_r2.step
        I = INT_[oINT+MP]
        if I != MP:
            for J in range(MP, IGH + 1):
                Z_[oZ+MP+J*s1Z] = Z_[oZ+I+J*s1Z]
                Z_[oZ+I+J*s1Z] = 0.0
            Z_[oZ+I+MP*s1Z] = 1.0
    return
