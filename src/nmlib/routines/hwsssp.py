from .hwsss1 import hwsss1
from .pimach import pimach

def hwsssp(_TS, _TF, _M, _MBDCND, _BDTS, _BDTF, _PS, _PF, _N, _NBDCND, _BDPS, _BDPF, _ELMBDA, _F, _IDIMF, _PERTRB, _IERROR, _W):
    """Solve a finite difference approximation to the Helmholtz equation in spherical coordinates and on the surface of the unit sphere (radius of 1)."""
    TS = _TS[0][_TS[1]]
    TF = _TF[0][_TF[1]]
    M = _M[0][_M[1]]
    MBDCND = _MBDCND[0][_MBDCND[1]]
    PS = _PS[0][_PS[1]]
    PF = _PF[0][_PF[1]]
    N = _N[0][_N[1]]
    NBDCND = _NBDCND[0][_NBDCND[1]]
    ELMBDA = _ELMBDA[0][_ELMBDA[1]]
    IDIMF = _IDIMF[0][_IDIMF[1]]
    PERTRB_, oPERTRB = _PERTRB
    IERROR_, oIERROR = _IERROR
    PI = DUM = TPI = 0.0
    BDTS_, oBDTS_ = _BDTS
    oBDTS = oBDTS_ - 1
    BDTF_, oBDTF_ = _BDTF
    oBDTF = oBDTF_ - 1
    BDPS_, oBDPS_ = _BDPS
    oBDPS = oBDPS_ - 1
    BDPF_, oBDPF_ = _BDPF
    oBDPF = oBDPF_ - 1
    F_, oF_ = _F
    s1F = IDIMF
    oF = oF_ - s1F - 1
    W_, oW_ = _W
    oW = oW_ - 1
    PI = pimach(([DUM], 0))
    TPI = 2.0*PI
    IERROR_[oIERROR] = 0
    if TS < 0.0 or TF > PI:
        IERROR_[oIERROR] = 1
    if TS >= TF:
        IERROR_[oIERROR] = 2
    if MBDCND < 1 or MBDCND > 9:
        IERROR_[oIERROR] = 3
    if PS < 0.0 or PF > TPI:
        IERROR_[oIERROR] = 4
    if PS >= PF:
        IERROR_[oIERROR] = 5
    if N < 5:
        IERROR_[oIERROR] = 6
    if M < 5:
        IERROR_[oIERROR] = 7
    if NBDCND < 0 or NBDCND > 4:
        IERROR_[oIERROR] = 8
    if ELMBDA > 0.0:
        IERROR_[oIERROR] = 9
    if IDIMF < M + 1:
        IERROR_[oIERROR] = 10
    if (NBDCND == 1 or NBDCND == 2 or NBDCND == 4) and MBDCND >= 5:
        IERROR_[oIERROR] = 11
    if TS == 0.0 and (MBDCND == 3 or MBDCND == 4 or MBDCND == 8):
        IERROR_[oIERROR] = 12
    if TF == PI and (MBDCND == 2 or MBDCND == 3 or MBDCND == 6):
        IERROR_[oIERROR] = 13
    if (MBDCND == 5 or MBDCND == 6 or MBDCND == 9) and TS != 0.0:
        IERROR_[oIERROR] = 14
    if MBDCND >= 7 and TF != PI:
        IERROR_[oIERROR] = 15
    if IERROR_[oIERROR] != 0 and IERROR_[oIERROR] != 9:
        return
    hwsss1(_TS, _TF, _M, _MBDCND, _BDTS, _BDTF, _PS, _PF, _N, _NBDCND, _BDPS, _BDPF, _ELMBDA, _F, _IDIMF, _PERTRB, _W, (W_, oW+M+2), (W_, oW+2*M+3), (W_, oW+3*M+4), (W_, oW+4*M+5), (W_, oW+5*M+6), (W_, oW+6*M+7))
    W_[oW+1] = W_[oW+6*M+7] + 6*(M + 1)
    return
