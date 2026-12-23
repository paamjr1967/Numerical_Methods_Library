from .._rt import _common, _io

C_DML8SZ = _common('DML8SZ', 7)

def dstor1(_U, _YH, _V, _YP, _NTEMP, _NDISK, _NTAPE):
    """Subsidiary to DBVSUP"""
    NTEMP = _NTEMP[0][_NTEMP[1]]
    NDISK = _NDISK[0][_NDISK[1]]
    NTAPE = _NTAPE[0][_NTAPE[1]]
    J = NCTNF = 0
    U_, oU_ = _U
    oU = oU_ - 1
    YH_, oYH_ = _YH
    oYH = oYH_ - 1
    V_, oV_ = _V
    oV = oV_ - 1
    YP_, oYP_ = _YP
    oYP = oYP_ - 1
    NCTNF = C_DML8SZ[5]*C_DML8SZ[6]
    for J in range(1, NCTNF + 1):
        U_[oU+J] = YH_[oYH+J]
    if C_DML8SZ[3] != 1:
        if NTEMP == 1:
            return
        for J in range(1, C_DML8SZ[5] + 1):
            V_[oV+J] = 0.0
    else:
        if NTEMP != 0:
            for J in range(1, C_DML8SZ[5] + 1):
                V_[oV+J] = YP_[oYP+J]
            return
        for J in range(1, C_DML8SZ[5] + 1):
            V_[oV+J] = C_DML8SZ[0]*YP_[oYP+J]
    if NDISK == 1:
        _io.write(NTAPE, None, [*[_x for J_i in range(1, C_DML8SZ[5] + 1) for _x in [V_[oV+J_i]]], *[_x for J_i in range(1, NCTNF + 1) for _x in [U_[oU+J_i]]]])
    return
