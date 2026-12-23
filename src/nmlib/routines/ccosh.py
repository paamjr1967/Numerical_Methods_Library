from .._rt import ccos

CI = complex(0.0, 1.0)

def ccosh(_Z):
    """Compute the complex hyperbolic cosine."""
    CCOSH = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    CCOSH = ccos(CI*Z)
    return CCOSH
