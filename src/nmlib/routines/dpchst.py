from .._rt import _sign

ONE = 1.0
ZERO = 0.0

def dpchst(_ARG1, _ARG2):
    """DPCHIP Sign-Testing Routine"""
    DPCHST = 0.0
    ARG1 = _ARG1[0][_ARG1[1]]
    ARG2 = _ARG2[0][_ARG2[1]]
    DPCHST = _sign(ONE, ARG1)*_sign(ONE, ARG2)
    if ARG1 == ZERO or ARG2 == ZERO:
        DPCHST = ZERO
    return DPCHST
