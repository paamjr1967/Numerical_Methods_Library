from .._rt import _pow

def df1ws(_X):
    """Subsidiary to"""
    DF1WS = 0.0
    X = _X[0][_X[1]]
    DF1WS = 0.0
    if X - 0.33 != 0.0:
        DF1WS = _pow(abs(X - 0.33), -0.999)
    return DF1WS
