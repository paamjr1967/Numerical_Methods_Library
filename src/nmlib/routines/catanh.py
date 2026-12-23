from .catan import catan

CI = complex(0.0, 1.0)

def catanh(_Z):
    """Compute the arc hyperbolic tangent."""
    CATANH = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    CATANH = -(CI*catan(([CI*Z], 0)))
    return CATANH
