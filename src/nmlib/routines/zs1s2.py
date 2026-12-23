from .._rt import log
from .zabs import zabs
from .zexp import zexp
from .zlog import zlog

ZEROI = 0.0
ZEROR = 0.0

def zs1s2(_ZRR, _ZRI, _S1R, _S1I, _S2R, _S2I, _NZ, _ASCLE, _ALIM, _IUF):
    """Subsidiary to ZAIRY and ZBESK"""
    ZRR = _ZRR[0][_ZRR[1]]
    ZRI = _ZRI[0][_ZRI[1]]
    S1R_, oS1R = _S1R
    S1I_, oS1I = _S1I
    S2R_, oS2R = _S2R
    S2I_, oS2I = _S2I
    NZ_, oNZ = _NZ
    ASCLE = _ASCLE[0][_ASCLE[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    IUF_, oIUF = _IUF
    C1I_ = [0.0]
    C1R_ = [0.0]
    IDUM_ = [0]
    AA = ALN = AS1 = AS2 = S1DI = S1DR = 0.0
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            AS1 = zabs(_S1R, _S1I)
            AS2 = zabs(_S2R, _S2I)
            if not (S1R_[oS1R] == 0.0 and S1I_[oS1I] == 0.0):
                if AS1 == 0.0:
                    _p1 = 10
                    continue
                ALN = -ZRR - ZRR + log(AS1)
                S1DR = S1R_[oS1R]
                S1DI = S1I_[oS1I]
                S1R_[oS1R] = ZEROR
                S1I_[oS1I] = ZEROI
                AS1 = ZEROR
                if ALN < -ALIM:
                    _p1 = 10
                    continue
                zlog(([S1DR], 0), ([S1DI], 0), (C1R_, 0), (C1I_, 0), (IDUM_, 0))
                C1R_[0] = C1R_[0] - ZRR - ZRR
                C1I_[0] = C1I_[0] - ZRI - ZRI
                zexp((C1R_, 0), (C1I_, 0), _S1R, _S1I)
                AS1 = zabs(_S1R, _S1I)
                IUF_[oIUF] = IUF_[oIUF] + 1
            _p1 = 10
        if _p1 == 10:
            AA = max(AS1, AS2)
            if AA > ASCLE:
                return
            S1R_[oS1R] = ZEROR
            S1I_[oS1I] = ZEROI
            S2R_[oS2R] = ZEROR
            S2I_[oS2I] = ZEROI
            NZ_[oNZ] = 1
            IUF_[oIUF] = 0
            return
        break
