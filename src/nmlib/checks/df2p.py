from .._rt import sin

def df2p(_X):
    """Subsidiary to"""
    DF2P = 0.0
    X = _X[0][_X[1]]
    DF2P = sin(314.159*X)/(3.14159*X)
    return DF2P
