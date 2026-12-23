from .._rt import sqrt

def fqd1(_X):
    """Function evaluator for QNC79 and GAUS8 quick checks."""
    FQD1 = 0.0
    X = _X[0][_X[1]]
    FQD1 = 0.0
    if X > 0.0:
        FQD1 = 1.0/sqrt(X)
    return FQD1
