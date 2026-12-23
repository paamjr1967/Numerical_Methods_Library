def f0c(_X):
    """Subsidiary to"""
    F0C = 0.0
    X = _X[0][_X[1]]
    F0C = 1.0/(X*X + 0.0001)
    return F0C
