from .._rt import sin

def df1s(_X):
    """Subsidiary to"""
    DF1S = 0.0
    X = _X[0][_X[1]]
    DF1S = 2.0/(2.0 + sin(31.4159*X))
    return DF1S
