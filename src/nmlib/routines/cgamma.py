from .._rt import cexp
from .clngam import clngam

def cgamma(_Z):
    """Compute the complete Gamma function."""
    CGAMMA = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    CGAMMA = cexp(clngam(_Z))
    return CGAMMA
