def fdtrue(_X, _F, _D):
    """Compute exact function values for EVCHCK."""
    X = _X[0][_X[1]]
    F_, oF = _F
    D_, oD = _D
    FACT1 = FACT2 = XX = 0.0
    XX = X
    FACT1 = XX + 1
    FACT2 = XX - 2
    F_[oF] = XX*FACT1*FACT2
    D_[oD] = FACT1*FACT2 + XX*(FACT1 + FACT2)
    return
