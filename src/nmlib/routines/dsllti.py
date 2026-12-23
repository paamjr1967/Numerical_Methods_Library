from .dllti2 import dllti2

def dsllti(_N, _B, _X, _NELT, _IA, _JA, _A, _ISYM, _RWORK, _IWORK):
    """SLAP MSOLVE for LDL' (IC) Factorization. This routine acts as an interface between the SLAP generic MSOLVE calling convention and the routine that actually -1 computes (LDL')  B = X."""
    N = _N[0][_N[1]]
    NELT = _NELT[0][_NELT[1]]
    ISYM = _ISYM[0][_ISYM[1]]
    LOCDIN = LOCEL = LOCIEL = LOCJEL = NEL = 0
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
    NEL = IWORK_[oIWORK+1]
    LOCIEL = IWORK_[oIWORK+3]
    LOCJEL = IWORK_[oIWORK+2]
    LOCEL = IWORK_[oIWORK+4]
    LOCDIN = IWORK_[oIWORK+5]
    dllti2(_N, _B, _X, ([NEL], 0), (IWORK_, oIWORK+LOCIEL), (IWORK_, oIWORK+LOCJEL), (RWORK_, oRWORK+LOCEL), (RWORK_, oRWORK+LOCDIN))
    return
