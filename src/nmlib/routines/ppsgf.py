def ppsgf(_X, _IZ, _C, _A, _BH):
    """Subsidiary to BLKTRI"""
    PPSGF = 0.0
    X = _X[0][_X[1]]
    IZ = _IZ[0][_IZ[1]]
    SUM = 0.0
    J = 0
    C_, oC_ = _C
    oC = oC_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    BH_, oBH_ = _BH
    oBH = oBH_ - 1
    SUM = 0.0
    for J in range(1, IZ + 1):
        SUM = SUM - 1.0/(X - BH_[oBH+J])**2
    PPSGF = SUM
    return PPSGF
