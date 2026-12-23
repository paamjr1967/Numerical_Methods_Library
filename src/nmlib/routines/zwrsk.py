from .._rt import cos, sin
from .d1mach import d1mach
from .zabs import zabs
from .zbknu import zbknu
from .zrati import zrati

def zwrsk(_ZRR, _ZRI, _FNU, _KODE, _N, _YR, _YI, _NZ, _CWR, _CWI, _TOL, _ELIM, _ALIM):
    """Subsidiary to ZBESI and ZBESK"""
    ZRR = _ZRR[0][_ZRR[1]]
    ZRI = _ZRI[0][_ZRI[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    TOL = _TOL[0][_TOL[1]]
    ELIM = _ELIM[0][_ELIM[1]]
    ALIM = _ALIM[0][_ALIM[1]]
    NW_ = [0]
    ACT = ACW = ASCLE = CINUI = CINUR = CSCLR = CTI = CTR = C1I = C1R = C2I = C2R = 0.0
    PTI = PTR = RACT = STI = STR = 0.0
    I = 0
    YR_, oYR_ = _YR
    oYR = oYR_ - 1
    YI_, oYI_ = _YI
    oYI = oYI_ - 1
    CWR_, oCWR_ = _CWR
    oCWR = oCWR_ - 1
    CWI_, oCWI_ = _CWI
    oCWI = oCWI_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            NZ_[oNZ] = 0
            zbknu(_ZRR, _ZRI, _FNU, _KODE, ([2], 0), _CWR, _CWI, (NW_, 0), _TOL, _ELIM, _ALIM)
            if NW_[0] != 0:
                NZ_[oNZ] = -1
                if NW_[0] == -2:
                    NZ_[oNZ] = -2
                return
            zrati(_ZRR, _ZRI, _FNU, _N, _YR, _YI, _TOL)
            CINUR = 1.0
            CINUI = 0.0
            if KODE != 1:
                CINUR = cos(ZRI)
                CINUI = sin(ZRI)
            ACW = zabs((CWR_, oCWR+2), (CWI_, oCWI+2))
            ASCLE = 1000.0*d1mach(([1], 0))/TOL
            CSCLR = 1.0
            if not ACW > ASCLE:
                CSCLR = 1.0/TOL
            else:
                ASCLE = 1.0/ASCLE
                if ACW < ASCLE:
                    _p1 = 30
                    continue
                CSCLR = TOL
            _p1 = 30
        if _p1 == 30:
            C1R = CWR_[oCWR+1]*CSCLR
            C1I = CWI_[oCWI+1]*CSCLR
            C2R = CWR_[oCWR+2]*CSCLR
            C2I = CWI_[oCWI+2]*CSCLR
            STR = YR_[oYR+1]
            STI = YI_[oYI+1]
            PTR = STR*C1R - STI*C1I
            PTI = STR*C1I + STI*C1R
            PTR = PTR + C2R
            PTI = PTI + C2I
            CTR = ZRR*PTR - ZRI*PTI
            CTI = ZRR*PTI + ZRI*PTR
            ACT = zabs(([CTR], 0), ([CTI], 0))
            RACT = 1.0/ACT
            CTR = CTR*RACT
            CTI = -(CTI*RACT)
            PTR = CINUR*RACT
            PTI = CINUI*RACT
            CINUR = PTR*CTR - PTI*CTI
            CINUI = PTR*CTI + PTI*CTR
            YR_[oYR+1] = CINUR*CSCLR
            YI_[oYI+1] = CINUI*CSCLR
            if N == 1:
                return
            for I in range(2, N + 1):
                PTR = STR*CINUR - STI*CINUI
                CINUI = STR*CINUI + STI*CINUR
                CINUR = PTR
                STR = YR_[oYR+I]
                STI = YI_[oYI+I]
                YR_[oYR+I] = CINUR*CSCLR
                YI_[oYI+I] = CINUI*CSCLR
            return
        break
