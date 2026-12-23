from .qzhes import qzhes
from .qzit import qzit
from .qzval import qzval
from .qzvec import qzvec

def rgg(_NM, _N, _A, _B, _ALFR, _ALFI, _BETA, _MATZ, _Z, _IERR):
    """Compute the eigenvalues and eigenvectors for a real generalized eigenproblem."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    MATZ = _MATZ[0][_MATZ[1]]
    IERR_, oIERR = _IERR
    TF = False
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    B_, oB_ = _B
    s1B = NM
    oB = oB_ - s1B - 1
    ALFR_, oALFR_ = _ALFR
    oALFR = oALFR_ - 1
    ALFI_, oALFI_ = _ALFI
    oALFI = oALFI_ - 1
    BETA_, oBETA_ = _BETA
    oBETA = oBETA_ - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    if N <= NM:
        if MATZ != 0:
            TF = True
            qzhes(_NM, _N, _A, _B, ([TF], 0), _Z)
            qzit(_NM, _N, _A, _B, ([0.0], 0), ([TF], 0), _Z, _IERR)
            qzval(_NM, _N, _A, _B, _ALFR, _ALFI, _BETA, ([TF], 0), _Z)
            if IERR_[oIERR] != 0:
                return
            qzvec(_NM, _N, _A, _B, _ALFR, _ALFI, _BETA, _Z)
            return
        TF = False
        qzhes(_NM, _N, _A, _B, ([TF], 0), _Z)
        qzit(_NM, _N, _A, _B, ([0.0], 0), ([TF], 0), _Z, _IERR)
        qzval(_NM, _N, _A, _B, _ALFR, _ALFI, _BETA, ([TF], 0), _Z)
        return
    IERR_[oIERR] = 10*N
    return
