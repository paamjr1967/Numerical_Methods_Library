from .._rt import _sign
from .d1mach import d1mach

FOUR = 4.0
ONE = 1.0
TEN = 10.0
THREE = 3.0
TWO = 2.0
ZERO = 0.0

def dchfcm(_D1, _D2, _DELTA):
    """Check a single cubic for monotonicity."""
    DCHFCM = 0
    D1 = _D1[0][_D1[1]]
    D2 = _D2[0][_D2[1]]
    DELTA = _DELTA[0][_DELTA[1]]
    ISMON = ITRUE = 0
    A = B = EPS = PHI = 0.0
    EPS = TEN*d1mach(([4], 0))
    if DELTA == ZERO:
        if D1 == ZERO and D2 == ZERO:
            ISMON = 0
        else:
            ISMON = 2
    else:
        ITRUE = int(_sign(ONE, DELTA))
        A = D1/DELTA
        B = D2/DELTA
        if A < ZERO or B < ZERO:
            ISMON = 2
        elif A <= THREE - EPS and B <= THREE - EPS:
            ISMON = ITRUE
        elif A > FOUR + EPS and B > FOUR + EPS:
            ISMON = 2
        else:
            A = A - TWO
            B = B - TWO
            PHI = A*A + B*B + A*B - THREE
            if PHI < -EPS:
                ISMON = ITRUE
            elif PHI > EPS:
                ISMON = 2
            else:
                ISMON = 3*ITRUE
    DCHFCM = ISMON
    return DCHFCM
