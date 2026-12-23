IPARAM = [0, 2, 0, 10, 1, 0, 0, 0, 0]

def j4save(_IWHICH, _IVALUE, _ISET):
    """Save or recall global variables needed by error handling routines."""
    J4SAVE = 0
    IWHICH = _IWHICH[0][_IWHICH[1]]
    IVALUE = _IVALUE[0][_IVALUE[1]]
    ISET = _ISET[0][_ISET[1]]
    J4SAVE = IPARAM[IWHICH-1]
    if ISET:
        IPARAM[IWHICH-1] = IVALUE
    return J4SAVE
