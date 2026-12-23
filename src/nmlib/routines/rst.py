from .imtql1 import imtql1
from .imtql2 import imtql2

def rst(_NM, _N, _W, _E, _MATZ, _Z, _IERR):
    """Compute the eigenvalues and, optionally, the eigenvectors of a real symmetric tridiagonal matrix."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    MATZ = _MATZ[0][_MATZ[1]]
    IERR_, oIERR = _IERR
    I = J = 0
    W_, oW_ = _W
    oW = oW_ - 1
    E_, oE_ = _E
    oE = oE_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    if N <= NM:
        if MATZ != 0:
            for I in range(1, N + 1):
                for J in range(1, N + 1):
                    Z_[oZ+J+I*s1Z] = 0.0
                Z_[oZ+I+I*s1Z] = 1.0
            imtql2(_NM, _N, _W, _E, _Z, _IERR)
            return
        imtql1(_N, _W, _E, _IERR)
        return
    IERR_[oIERR] = 10*N
    return
