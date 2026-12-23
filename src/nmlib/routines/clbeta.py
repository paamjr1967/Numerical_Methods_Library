from .clngam import clngam
from .xermsg import xermsg

def clbeta(_A, _B):
    """Compute the natural logarithm of the complete Beta function."""
    CLBETA = complex(0.0, 0.0)
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    if A.real <= 0.0 or B.real <= 0.0:
        xermsg((['SLATEC'], 0), (['CLBETA'], 0), (['REAL PART OF BOTH ARGUMENTS MUST BE GT 0'], 0), ([1], 0), ([2], 0))
    CLBETA = clngam(_A) + clngam(_B) - clngam(([A + B], 0))
    return CLBETA
