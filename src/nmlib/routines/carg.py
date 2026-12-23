from .._rt import atan2

def carg(_Z):
    """Compute the argument of a complex number."""
    CARG = 0.0
    Z = _Z[0][_Z[1]]
    CARG = 0.0
    if Z.real != 0.0 or Z.imag != 0.0:
        CARG = atan2(Z.imag, Z.real)
    return CARG
