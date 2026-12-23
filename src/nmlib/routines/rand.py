from .._rt import _fmod, _idiv, _imod

IA1 = 1536
IA0 = 1029
IA1MA0 = 507
IC = 1731
IX1_ = [0]
IX0_ = [0]

def rand(_R):
    """Generate a uniformly distributed random number."""
    RAND = 0.0
    R = _R[0][_R[1]]
    IY0 = IY1 = 0
    if R < 0.0:
        RAND = float(IX1_[0]*2048 + IX0_[0])
        RAND = RAND/4194304.0
        return RAND
    if R > 0.0:
        IX1_[0] = int(_fmod(R, 1.0)*4194304.0 + 0.5)
        IX0_[0] = _imod(IX1_[0], 2048)
        IX1_[0] = _idiv(IX1_[0] - IX0_[0], 2048)
        RAND = float(IX1_[0]*2048 + IX0_[0])
        RAND = RAND/4194304.0
        return RAND
    IY0 = IA0*IX0_[0]
    IY1 = IA1*IX1_[0] + IA1MA0*(IX0_[0] - IX1_[0]) + IY0
    IY0 = IY0 + IC
    IX0_[0] = _imod(IY0, 2048)
    IY1 = IY1 + _idiv(IY0 - IX0_[0], 2048)
    IX1_[0] = _imod(IY1, 2048)
    RAND = float(IX1_[0]*2048 + IX0_[0])
    RAND = RAND/4194304.0
    return RAND
