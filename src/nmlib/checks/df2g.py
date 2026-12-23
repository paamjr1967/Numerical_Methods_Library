from .._rt import cos, sin

def df2g(_X):
    """Subsidiary to"""
    DF2G = 0.0
    X = _X[0][_X[1]]
    DF2G = X*sin(30.0*X)*cos(50.0*X)
    return DF2G
