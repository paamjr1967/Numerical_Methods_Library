from .._rt import _io, sin
from ..routines.hwsssp import hwsssp
from ..routines.pimach import pimach

def qxssp(_LUN, _KPRINT, _IPASS):
    """"""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    PERTRB_ = [0.0]
    IERROR_ = [0]
    PI = DUM = ERMAX = TS = TF = PS = PF = ELMBDA = DTHETA = DPHI = BDTS = BDPS = 0.0
    BDPF = ERR = Z = 0.0
    M = MBDCND = N = NBDCND = IDIMF = MP1 = I = NP1 = J = 0
    F = [0.0]*1687
    BDTF = [0.0]*373
    SINT = [0.0]*319
    SINP = [0.0]*373
    W = [0.0]*1500
    PI = pimach(([DUM], 0))
    ERMAX = 0.005
    TS = 0.0
    TF = PI/2.0
    M = 18
    MBDCND = 6
    PS = 0.0
    PF = PI + PI
    N = 72
    NBDCND = 0
    ELMBDA = 0.0
    IDIMF = 19
    DTHETA = TF/M
    MP1 = M + 1
    for I in range(1, MP1 + 1):
        SINT[I-1] = sin((I - 1)*DTHETA)
    DPHI = (PI + PI)/N
    NP1 = N + 1
    for J in range(1, NP1 + 1):
        SINP[J-1] = sin((J - 1)*DPHI)
    for J in range(1, NP1 + 1):
        for I in range(1, MP1 + 1):
            F[I+J*19-20] = 2.0 - 6.0*(SINT[I-1]*SINP[J-1])**2
    for J in range(1, NP1 + 1):
        BDTF[J-1] = 0.0
    hwsssp(([TS], 0), ([TF], 0), ([M], 0), ([MBDCND], 0), ([BDTS], 0), (BDTF, 0), ([PS], 0), ([PF], 0), ([N], 0), ([NBDCND], 0), ([BDPS], 0), ([BDPF], 0), ([ELMBDA], 0), (F, 0), ([IDIMF], 0), (PERTRB_, 0), (IERROR_, 0), (W, 0))
    ERR = 0.0
    for J in range(1, NP1 + 1):
        for I in range(1, MP1 + 1):
            Z = abs(F[I+J*19-20] - (SINT[I-1]*SINP[J-1])**2 - F[0])
            if Z > ERR:
                ERR = Z
    IPASS_[oIPASS] = 1
    if ERR > ERMAX:
        IPASS_[oIPASS] = 0
    if KPRINT == 0:
        return
    if KPRINT >= 2 or IPASS_[oIPASS] == 0:
        _io.write(LUN, "'1',20X,'SUBROUTINE HWSSSP EXAMPLE'///                            10X,'THE OUTPUT FROM THE NCAR CONTROL DATA 7600 WAS'//            32X,'IERROR = 0'/                                                 18X,'DISCRETIZATION ERROR = 3.38107E-03'/                         12X,'REQUIRED LENGTH OF W ARRAY = 600'//                          10X,'THE OUTPUT FROM YOUR COMPUTER IS'//                          32X,'IERROR =',I2/                                                18X,'DISCRETIZATION ERROR =',1PE12.5 /                            12X,'REQUIRED LENGTH OF W ARRAY =',I4", [IERROR_[0], ERR, int(W[0])])
        if IPASS_[oIPASS] == 1:
            _io.write(LUN, "60X,'PASS'/", [])
        else:
            _io.write(LUN, "60X,'FAIL'/", [])
    return
