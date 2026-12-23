from .._rt import _pow

def df3g(_X):
    """Subsidiary to"""
    DF3G = 0.0
    X = _X[0][_X[1]]
    DF3G = _pow(abs(X - 0.33), -0.9)
    return DF3G
