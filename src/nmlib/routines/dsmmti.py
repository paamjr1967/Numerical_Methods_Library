from .dsmmi2 import dsmmi2

def dsmmti(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK):
    """SLAP MSOLVE for LDU Factorization of Normal Equations. This routine acts as an interface between the SLAP generic MMTSLV calling convention and the routine that actually -1 computes  [(LDU)*(LDU)']  B = X."""
    N = _N[0][_N[1]]
    NELT = _NELT[0][_NELT[1]]
    ISYM = _ISYM[0][_ISYM[1]]
    LOCDIN = LOCIL = LOCIU = LOCJL = LOCJU = LOCL = LOCU = 0
    B_, oB_ = _B
    oB = oB_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    IA_, oIA_ = _IA
    oIA = oIA_ - 1
    JA_, oJA_ = _JA
    oJA = oJA_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    RWORK_, oRWORK_ = _RWORK
    oRWORK = oRWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    LOCIL = IWORK_[oIWORK+1]
    LOCJL = IWORK_[oIWORK+2]
    LOCIU = IWORK_[oIWORK+3]
    LOCJU = IWORK_[oIWORK+4]
    LOCL = IWORK_[oIWORK+5]
    LOCDIN = IWORK_[oIWORK+6]
    LOCU = IWORK_[oIWORK+7]
    dsmmi2(_N, _B, _X, (IWORK_, oIWORK+LOCIL), (IWORK_, oIWORK+LOCJL), (RWORK_, oRWORK+LOCL), (RWORK_, oRWORK+LOCDIN), (IWORK_, oIWORK+LOCIU), (IWORK_, oIWORK+LOCJU), (RWORK_, oRWORK+LOCU))
    return
