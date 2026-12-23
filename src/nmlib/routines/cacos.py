from .casin import casin

PI2 = 1.5707963267948966

def cacos(_Z):
    """Compute the complex arc cosine."""
    CACOS = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    CACOS = PI2 - casin(_Z)
    return CACOS
