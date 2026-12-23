from .f5s import f5s

def t5(_X):
    """Subsidiary to"""
    T5 = 0.0
    X = _X[0][_X[1]]
    A = B = X1 = Y = 0.0
    A = 0.0
    B = 1.0
    X1 = X + 1.0
    Y = (B - A)/X1 + A
    T5 = (B - A)*f5s(([Y], 0))/X1/X1
    return T5
