from .cacos import cacos

CI = complex(0.0, 1.0)

def cacosh(_Z):
    """Compute the arc hyperbolic cosine."""
    CACOSH = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    CACOSH = CI*cacos(_Z)
    return CACOSH
