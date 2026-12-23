from .casin import casin

CI = complex(0.0, 1.0)

def casinh(_Z):
    """Compute the arc hyperbolic sine."""
    CASINH = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    CASINH = -(CI*casin(([CI*Z], 0)))
    return CASINH
