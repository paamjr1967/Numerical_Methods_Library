from .de1 import de1

def dei(_X):
    """Compute the exponential integral Ei(X)."""
    DEI = 0.0
    X = _X[0][_X[1]]
    DEI = -de1(([-X], 0))
    return DEI
