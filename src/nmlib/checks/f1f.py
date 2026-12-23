def f1f(_X):
    """Subsidiary to"""
    F1F = 0.0
    X = _X[0][_X[1]]
    X1 = Y = 0.0
    X1 = X + 1.0
    F1F = 5.0/X1/X1
    Y = 5.0/X1
    if Y > 3.141592653589793:
        F1F = 0.0
    return F1F
