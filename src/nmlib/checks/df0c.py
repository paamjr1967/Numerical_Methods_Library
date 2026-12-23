def df0c(_X):
    """Subsidiary to"""
    DF0C = 0.0
    X = _X[0][_X[1]]
    DF0C = 1.0/(X*X + 0.0001)
    return DF0C
