from .._rt import _common, _external

C_ML8SZ = _common('ML8SZ', 7)
C_MLIVP = _common('MLIVP', 1)

def bvder(_X, _Y, _YP, _G, _IPAR):
    """Subsidiary to BVSUP"""
    X = _X[0][_X[1]]
    IPAR = _IPAR[0][_IPAR[1]]
    NA = J = L = 0
    Y_, oY_ = _Y
    oY = oY_ - 1
    YP_, oYP_ = _YP
    oYP = oYP_ - 1
    G_, oG_ = _G
    oG = oG_ - 1
    if C_ML8SZ[4] > 0:
        _external('UIVP')(_X, (Y_, oY+C_ML8SZ[4]+1), (YP_, oYP+C_ML8SZ[4]+1))
    C_MLIVP[0] = C_ML8SZ[4]
    NA = 1
    for K in range(1, C_ML8SZ[6] + 1):
        _external('FMAT')(_X, (Y_, oY+NA), (YP_, oYP+NA))
        C_MLIVP[0] = C_MLIVP[0] - C_ML8SZ[5]
        NA = NA + C_ML8SZ[5]
    if C_ML8SZ[3] != 1:
        return
    _external('FMAT')(_X, (Y_, oY+NA), (YP_, oYP+NA))
    if C_ML8SZ[2] == 0:
        return
    if X != C_ML8SZ[1]:
        if C_ML8SZ[4] == 0:
            _external('GVEC')(_X, _G)
        if C_ML8SZ[4] > 0:
            _external('UVEC')(_X, (Y_, oY+C_ML8SZ[4]+1), _G)
        C_ML8SZ[1] = X
    for J in range(1, C_ML8SZ[5] + 1):
        L = NA + J - 1
        YP_[oYP+L] = YP_[oYP+L] + G_[oG+J]/C_ML8SZ[0]
    return
