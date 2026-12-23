from .._rt import sin

def df2s(_X):
    """Subsidiary to"""
    DF2S = 0.0
    X = _X[0][_X[1]]
    DF2S = 100.0
    if X != 0.0:
        DF2S = sin(314.159*X)/(3.14159*X)
    return DF2S
