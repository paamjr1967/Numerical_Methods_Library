from .._rt import _idiv

I_ = [0]
IC_ = [0]
MI_ = [0]

def dbeg(_RESET):
    """Generate random numbers."""
    DBEG = 0.0
    RESET_, oRESET = _RESET
    if RESET_[oRESET]:
        MI_[0] = 891
        I_[0] = 7
        IC_[0] = 0
        RESET_[oRESET] = False
    IC_[0] = IC_[0] + 1
    while True:
        I_[0] = I_[0]*MI_[0]
        I_[0] = I_[0] - 1000*_idiv(I_[0], 1000)
        if IC_[0] >= 5:
            IC_[0] = 0
            continue
        break
    DBEG = float(I_[0] - 500)/1001.0
    return DBEG
