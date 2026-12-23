from .._rt import sqrt

def crotg(_CA, _CB, _C, _S):
    """Construct a Givens transformation."""
    CA_, oCA = _CA
    CB = _CB[0][_CB[1]]
    C_, oC = _C
    S_, oS = _S
    NORM = SCALE = 0.0
    ALPHA = complex(0.0, 0.0)
    if abs(CA_[oCA]) == 0.0:
        C_[oC] = 0.0
        S_[oS] = complex(1.0, 0.0)
        CA_[oCA] = CB
    else:
        SCALE = abs(CA_[oCA]) + abs(CB)
        NORM = SCALE*sqrt(abs(CA_[oCA]/SCALE)**2 + abs(CB/SCALE)**2)
        ALPHA = CA_[oCA]/abs(CA_[oCA])
        C_[oC] = abs(CA_[oCA])/NORM
        S_[oS] = ALPHA*CB.conjugate()/NORM
        CA_[oCA] = ALPHA*NORM
    return
