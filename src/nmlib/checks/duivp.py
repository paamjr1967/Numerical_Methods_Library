from .._rt import _stop

def duivp(_X, _Y, _YP):
    """Dummy routine for DBVSUP quick check."""
    X = _X[0][_X[1]]
    Y_, oY_ = _Y
    oY = oY_ - 1
    YP_, oYP_ = _YP
    oYP = oYP_ - 1
    _stop('DUIVP')
