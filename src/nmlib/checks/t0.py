from .f0s import f0s

def t0(_X):
    """Subsidiary to"""
    T0 = 0.0
    X = _X[0][_X[1]]
    A = B = X1 = Y = 0.0
    A = 0.0
    B = 1.0
    X1 = X + 1.0
    Y = (B - A)/X1 + A
    T0 = (B - A)*f0s(([Y], 0))/X1/X1
    return T0
