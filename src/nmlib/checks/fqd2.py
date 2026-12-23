from .._rt import cos, exp

def fqd2(_X):
    """Function evaluator for QNC79 and GAUS8 quick checks."""
    FQD2 = 0.0
    X = _X[0][_X[1]]
    FQD2 = exp(X)*cos(10.0*X)
    return FQD2
