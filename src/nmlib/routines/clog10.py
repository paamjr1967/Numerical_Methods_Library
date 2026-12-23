from .._rt import clog

ALOGE = 0.4342944819032518

def clog10(_Z):
    """Compute the principal value of the complex base 10 logarithm."""
    CLOG10 = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    CLOG10 = ALOGE*clog(Z)
    return CLOG10
