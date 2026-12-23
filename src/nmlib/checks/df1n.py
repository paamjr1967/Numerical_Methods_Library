def df1n(_X):
    """Subsidiary to"""
    DF1N = 0.0
    X = _X[0][_X[1]]
    DF1N = 1.0/(X**4 + X*X + 1.0)
    return DF1N
