def ortran(_NM, _N, _LOW, _IGH, _A, _ORT, _Z):
    """Accumulate orthogonal similarity transformations in the reduction of real general matrix by ORTHES."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    LOW = _LOW[0][_LOW[1]]
    IGH = _IGH[0][_IGH[1]]
    I = J = KL = MM = MP = MP1 = 0
    G = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    ORT_, oORT_ = _ORT
    oORT = oORT_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    for I in range(1, N + 1):
        for J in range(1, N + 1):
            Z_[oZ+I+J*s1Z] = 0.0
        Z_[oZ+I+I*s1Z] = 1.0
    KL = IGH - LOW - 1
    if KL < 1:
        return
    for MM in range(1, KL + 1):
        MP = IGH - MM
        if A_[oA+MP+(MP - 1)*s1A] != 0.0:
            MP1 = MP + 1
            for I in range(MP1, IGH + 1):
                ORT_[oORT+I] = A_[oA+I+(MP - 1)*s1A]
            for J in range(MP, IGH + 1):
                G = 0.0
                for I in range(MP, IGH + 1):
                    G = G + ORT_[oORT+I]*Z_[oZ+I+J*s1Z]
                G = G/ORT_[oORT+MP]/A_[oA+MP+(MP - 1)*s1A]
                for I in range(MP, IGH + 1):
                    Z_[oZ+I+J*s1Z] = Z_[oZ+I+J*s1Z] + G*ORT_[oORT+I]
    return
