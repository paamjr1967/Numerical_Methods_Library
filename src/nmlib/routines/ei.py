from .e1 import e1

def ei(_X):
    """Compute the exponential integral Ei(X)."""
    EI = 0.0
    X = _X[0][_X[1]]
    EI = -e1(([-X], 0))
    return EI
