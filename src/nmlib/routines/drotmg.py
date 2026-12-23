GAM = 4096.0
ONE = 1.0
RGAMSQ = 5.9604645e-08
ZERO = 0.0
GAMSQ = 16777216.0
TWO = 2.0

def drotmg(_DD1, _DD2, _DX1, _DY1, _DPARAM):
    """Construct a modified Givens transformation."""
    DD1_, oDD1 = _DD1
    DD2_, oDD2 = _DD2
    DX1_, oDX1 = _DX1
    DY1 = _DY1[0][_DY1[1]]
    DH11 = DH12 = DH21 = DH22 = DP1 = DP2 = DQ1 = DQ2 = DU = DFLAG = DTEMP = 0.0
    IGO = 0
    DPARAM_, oDPARAM_ = _DPARAM
    oDPARAM = oDPARAM_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            if not DD1_[oDD1] < ZERO:
                DP2 = DD2_[oDD2]*DY1
                if DP2 == ZERO:
                    DFLAG = -TWO
                    DPARAM_[oDPARAM+1] = DFLAG
                    return
                DP1 = DD1_[oDD1]*DX1_[oDX1]
                DQ2 = DP2*DY1
                DQ1 = DP1*DX1_[oDX1]
                if abs(DQ1) > abs(DQ2):
                    DH21 = -(DY1/DX1_[oDX1])
                    DH12 = DP2/DP1
                    DU = ONE - DH12*DH21
                    if DU <= ZERO:
                        _p1 = 60
                        continue
                    DFLAG = ZERO
                    DD1_[oDD1] = DD1_[oDD1]/DU
                    DD2_[oDD2] = DD2_[oDD2]/DU
                    DX1_[oDX1] = DX1_[oDX1]*DU
                    _p1 = 100
                    continue
                if DQ2 < ZERO:
                    _p1 = 60
                    continue
                DFLAG = ONE
                DH11 = DP1/DP2
                DH22 = DX1_[oDX1]/DY1
                DU = ONE + DH11*DH22
                DTEMP = DD2_[oDD2]/DU
                DD2_[oDD2] = DD1_[oDD1]/DU
                DD1_[oDD1] = DTEMP
                DX1_[oDX1] = DY1*DU
                _p1 = 100
                continue
            _p1 = 60
        if _p1 == 60:
            DFLAG = -ONE
            DH11 = ZERO
            DH12 = ZERO
            DH21 = ZERO
            DH22 = ZERO
            DD1_[oDD1] = ZERO
            DD2_[oDD2] = ZERO
            DX1_[oDX1] = ZERO
            _p1 = 220
            continue
        if _p1 == 70:
            if DFLAG >= ZERO:
                if DFLAG == ZERO:
                    DH11 = ONE
                    DH22 = ONE
                    DFLAG = -ONE
                    _p1 = 90
                    continue
                DH21 = -ONE
                DH12 = ONE
                DFLAG = -ONE
            _p1 = 90
        if _p1 == 90:
            _p1 = IGO
            continue
            _p1 = 100
        if _p1 == 100:
            _p1 = 110
        if _p1 == 110:
            if not DD1_[oDD1] <= RGAMSQ:
                _p1 = 130
                continue
            if DD1_[oDD1] == ZERO:
                _p1 = 160
                continue
            IGO = 120
            _p1 = 70
            continue
        if _p1 == 120:
            DD1_[oDD1] = DD1_[oDD1]*(GAM*GAM)
            DX1_[oDX1] = DX1_[oDX1]/GAM
            DH11 = DH11/GAM
            DH12 = DH12/GAM
            _p1 = 110
            continue
        if _p1 == 130:
            _p1 = 140
        if _p1 == 140:
            if not DD1_[oDD1] >= GAMSQ:
                _p1 = 160
                continue
            IGO = 150
            _p1 = 70
            continue
        if _p1 == 150:
            DD1_[oDD1] = DD1_[oDD1]/(GAM*GAM)
            DX1_[oDX1] = DX1_[oDX1]*GAM
            DH11 = DH11*GAM
            DH12 = DH12*GAM
            _p1 = 140
            continue
        if _p1 == 160:
            _p1 = 170
        if _p1 == 170:
            if not abs(DD2_[oDD2]) <= RGAMSQ:
                _p1 = 190
                continue
            if DD2_[oDD2] == ZERO:
                _p1 = 220
                continue
            IGO = 180
            _p1 = 70
            continue
        if _p1 == 180:
            DD2_[oDD2] = DD2_[oDD2]*(GAM*GAM)
            DH21 = DH21/GAM
            DH22 = DH22/GAM
            _p1 = 170
            continue
        if _p1 == 190:
            _p1 = 200
        if _p1 == 200:
            if not abs(DD2_[oDD2]) >= GAMSQ:
                _p1 = 220
                continue
            IGO = 210
            _p1 = 70
            continue
        if _p1 == 210:
            DD2_[oDD2] = DD2_[oDD2]/(GAM*GAM)
            DH21 = DH21*GAM
            DH22 = DH22*GAM
            _p1 = 200
            continue
        if _p1 == 220:
            _t2 = DFLAG
            if _t2 < 0:
                _p1 = 250
                continue
            if _t2 == 0:
                _p1 = 230
                continue
            _p1 = 240
            continue
        if _p1 == 230:
            DPARAM_[oDPARAM+3] = DH21
            DPARAM_[oDPARAM+4] = DH12
            DPARAM_[oDPARAM+1] = DFLAG
            return
        if _p1 == 240:
            DPARAM_[oDPARAM+2] = DH11
            DPARAM_[oDPARAM+5] = DH22
            DPARAM_[oDPARAM+1] = DFLAG
            return
        if _p1 == 250:
            DPARAM_[oDPARAM+2] = DH11
            DPARAM_[oDPARAM+3] = DH21
            DPARAM_[oDPARAM+4] = DH12
            DPARAM_[oDPARAM+5] = DH22
            DPARAM_[oDPARAM+1] = DFLAG
            return
        break
