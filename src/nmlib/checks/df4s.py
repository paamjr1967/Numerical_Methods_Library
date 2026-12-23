from .._rt import _pow

def df4s(_X):
    """Subsidiary to"""
    DF4S = 0.0
    X = _X[0][_X[1]]
    DF4S = 0.0
    if X - 0.33 != 0.0:
        DF4S = _pow(abs(X - 0.33), -0.999)
    return DF4S
