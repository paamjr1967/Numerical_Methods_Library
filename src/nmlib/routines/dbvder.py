from .._rt import _common, _external

C_DML8SZ = _common('DML8SZ', 7)
C_DMLIVP = _common('DMLIVP', 1)

def dbvder(_X, _Y, _YP, _G, _IPAR):
    """Subsidiary to DBVSUP"""
    X = _X[0][_X[1]]
    IPAR = _IPAR[0][_IPAR[1]]
    J = L = NA = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    YP_, oYP_ = _YP
    oYP = oYP_ - 1
    G_, oG_ = _G
    oG = oG_ - 1
    if C_DML8SZ[4] > 0:
        _external('DUIVP')(_X, (Y_, oY+C_DML8SZ[4]+1), (YP_, oYP+C_DML8SZ[4]+1))
    C_DMLIVP[0] = C_DML8SZ[4]
    NA = 1
    for K in range(1, C_DML8SZ[6] + 1):
        _external('DFMAT')(_X, (Y_, oY+NA), (YP_, oYP+NA))
        C_DMLIVP[0] = C_DMLIVP[0] - C_DML8SZ[5]
        NA = NA + C_DML8SZ[5]
    if C_DML8SZ[3] != 1:
        return
    _external('DFMAT')(_X, (Y_, oY+NA), (YP_, oYP+NA))
    if C_DML8SZ[2] == 0:
        return
    if X != C_DML8SZ[1]:
        if C_DML8SZ[4] == 0:
            _external('DGVEC')(_X, _G)
        if C_DML8SZ[4] > 0:
            _external('DUVEC')(_X, (Y_, oY+C_DML8SZ[4]+1), _G)
        C_DML8SZ[1] = X
    for J in range(1, C_DML8SZ[5] + 1):
        L = NA + J - 1
        YP_[oYP+L] = YP_[oYP+L] + G_[oG+J]/C_DML8SZ[0]
    return
