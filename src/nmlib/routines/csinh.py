from .._rt import csin

CI = complex(0.0, 1.0)

def csinh(_Z):
    """Compute the complex hyperbolic sine."""
    CSINH = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    CSINH = -(CI*csin(CI*Z))
    return CSINH
