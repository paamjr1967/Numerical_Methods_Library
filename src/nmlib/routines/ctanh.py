from .ctan import ctan

CI = complex(0.0, 1.0)

def ctanh(_Z):
    """Compute the complex hyperbolic tangent."""
    CTANH = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    CTANH = -(CI*ctan(([CI*Z], 0)))
    return CTANH
