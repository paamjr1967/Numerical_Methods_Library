from .._rt import sqrt

def drotg(_DA, _DB, _DC, _DS):
    """Construct a plane Givens rotation."""
    DA_, oDA = _DA
    DB_, oDB = _DB
    DC_, oDC = _DC
    DS_, oDS = _DS
    U = V = R = 0.0
    if abs(DA_[oDA]) <= abs(DB_[oDB]):
        if DB_[oDB] == 0.0:
            DC_[oDC] = 1.0
            DS_[oDS] = 0.0
            return
        U = DB_[oDB] + DB_[oDB]
        V = DA_[oDA]/U
        DA_[oDA] = sqrt(0.25 + V*V)*U
        DS_[oDS] = DB_[oDB]/DA_[oDA]
        DC_[oDC] = V*(DS_[oDS] + DS_[oDS])
        if DC_[oDC] == 0.0:
            DB_[oDB] = 1.0
            return
        DB_[oDB] = 1.0/DC_[oDC]
        return
    U = DA_[oDA] + DA_[oDA]
    V = DB_[oDB]/U
    R = sqrt(0.25 + V*V)*U
    DC_[oDC] = DA_[oDA]/R
    DS_[oDS] = V*(DC_[oDC] + DC_[oDC])
    DB_[oDB] = DS_[oDS]
    DA_[oDA] = R
    return
