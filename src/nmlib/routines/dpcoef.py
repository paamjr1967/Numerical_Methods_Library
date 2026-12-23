from .._rt import _idiv
from .dp1vlu import dp1vlu

def dpcoef(_L, _C, _TC, _A):
    """Convert the DPOLFT coefficients to Taylor series form."""
    L = _L[0][_L[1]]
    C = _C[0][_C[1]]
    I = LL = LLP1 = LLP2 = NEW = NR = 0
    FAC = SAVE = 0.0
    TC_, oTC_ = _TC
    oTC = oTC_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    LL = abs(L)
    LLP1 = LL + 1
    dp1vlu(([LL], 0), ([LL], 0), _C, (TC_, oTC+1), (TC_, oTC+2), _A)
    if not LL < 2:
        FAC = 1.0
        for I in range(3, LLP1 + 1):
            FAC = FAC*(I - 1)
            TC_[oTC+I] = TC_[oTC+I]/FAC
    if L >= 0:
        return
    NR = _idiv(LLP1, 2)
    LLP2 = LL + 2
    for I in range(1, NR + 1):
        SAVE = TC_[oTC+I]
        NEW = LLP2 - I
        TC_[oTC+I] = TC_[oTC+NEW]
        TC_[oTC+NEW] = SAVE
    return
