from .._rt import _pow

def df2n(_X):
    """Subsidiary to"""
    DF2N = 0.0
    X = _X[0][_X[1]]
    DF2N = _pow(X, -0.9)
    return DF2N
