from .._rt import _io

def comp(_IERACT, _IEREXP, _LOUT, _KPRINT):
    """Compare actual and expected values of error flag."""
    COMP = False
    IERACT = _IERACT[0][_IERACT[1]]
    IEREXP = _IEREXP[0][_IEREXP[1]]
    LOUT = _LOUT[0][_LOUT[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    if IERACT == IEREXP:
        COMP = True
        if KPRINT >= 3:
            _io.write(LOUT, "'     OK.'", [])
    else:
        COMP = False
        if KPRINT >= 3:
            _io.write(LOUT, "' *** COMPARE FAILED -- IERR =',I5", [IERACT])
    return COMP
