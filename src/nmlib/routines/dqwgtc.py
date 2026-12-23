def dqwgtc(_X, _C, _P2, _P3, _P4, _KP):
    """This function subprogram is used together with the routine DQAWC and defines the WEIGHT function."""
    DQWGTC = 0.0
    X = _X[0][_X[1]]
    C = _C[0][_C[1]]
    P2 = _P2[0][_P2[1]]
    P3 = _P3[0][_P3[1]]
    P4 = _P4[0][_P4[1]]
    KP = _KP[0][_KP[1]]
    DQWGTC = 1.0/(X - C)
    return DQWGTC
