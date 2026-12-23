from .._rt import _aint, cexp
from .clngam import clngam
from .xerclr import xerclr
from .xgetf import xgetf
from .xsetf import xsetf

def cgamr(_Z):
    """Compute the reciprocal of the Gamma function."""
    CGAMR = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    IROLD_ = [0]
    X = 0.0
    CGAMR = complex(0.0, 0.0)
    X = Z.real
    if X <= 0.0 and _aint(X) == X and Z.imag == 0.0:
        return CGAMR
    xgetf((IROLD_, 0))
    xsetf(([1], 0))
    CGAMR = clngam(_Z)
    xerclr()
    xsetf((IROLD_, 0))
    CGAMR = cexp(-CGAMR)
    return CGAMR
