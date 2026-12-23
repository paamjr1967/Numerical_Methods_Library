from .._rt import _pow

def df1c(_X):
    """Subsidiary to"""
    DF1C = 0.0
    X = _X[0][_X[1]]
    DF1C = 0.0
    if X != 0.33:
        DF1C = (X - 0.5)*_pow(abs(X - 0.33), -0.9)
    return DF1C
