ZERO = 0.0
ONE = 1.0
TWO = 2.0
GAM = 4096.0
GAMSQ = 16777200.0
RGAMSQ = 5.96046e-08

def srotmg(_SD1, _SD2, _SX1, _SY1, _SPARAM):
    """Construct a modified Givens transformation."""
    SD1_, oSD1 = _SD1
    SD2_, oSD2 = _SD2
    SX1_, oSX1 = _SX1
    SY1 = _SY1[0][_SY1[1]]
    SP2 = SFLAG = SP1 = SQ2 = SQ1 = SH21 = SH12 = SU = SH11 = SH22 = STEMP = 0.0
    IGO = 0
    SPARAM_, oSPARAM_ = _SPARAM
    oSPARAM = oSPARAM_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            if not SD1_[oSD1] < ZERO:
                SP2 = SD2_[oSD2]*SY1
                if SP2 == ZERO:
                    SFLAG = -TWO
                    SPARAM_[oSPARAM+1] = SFLAG
                    return
                SP1 = SD1_[oSD1]*SX1_[oSX1]
                SQ2 = SP2*SY1
                SQ1 = SP1*SX1_[oSX1]
                if abs(SQ1) > abs(SQ2):
                    SH21 = -(SY1/SX1_[oSX1])
                    SH12 = SP2/SP1
                    SU = ONE - SH12*SH21
                    if SU <= ZERO:
                        _p1 = 60
                        continue
                    SFLAG = ZERO
                    SD1_[oSD1] = SD1_[oSD1]/SU
                    SD2_[oSD2] = SD2_[oSD2]/SU
                    SX1_[oSX1] = SX1_[oSX1]*SU
                    _p1 = 100
                    continue
                if SQ2 < ZERO:
                    _p1 = 60
                    continue
                SFLAG = ONE
                SH11 = SP1/SP2
                SH22 = SX1_[oSX1]/SY1
                SU = ONE + SH11*SH22
                STEMP = SD2_[oSD2]/SU
                SD2_[oSD2] = SD1_[oSD1]/SU
                SD1_[oSD1] = STEMP
                SX1_[oSX1] = SY1*SU
                _p1 = 100
                continue
            _p1 = 60
        if _p1 == 60:
            SFLAG = -ONE
            SH11 = ZERO
            SH12 = ZERO
            SH21 = ZERO
            SH22 = ZERO
            SD1_[oSD1] = ZERO
            SD2_[oSD2] = ZERO
            SX1_[oSX1] = ZERO
            _p1 = 220
            continue
        if _p1 == 70:
            if SFLAG >= ZERO:
                if SFLAG == ZERO:
                    SH11 = ONE
                    SH22 = ONE
                    SFLAG = -ONE
                    _p1 = 90
                    continue
                SH21 = -ONE
                SH12 = ONE
                SFLAG = -ONE
            _p1 = 90
        if _p1 == 90:
            _p1 = IGO
            continue
            _p1 = 100
        if _p1 == 100:
            _p1 = 110
        if _p1 == 110:
            if not SD1_[oSD1] <= RGAMSQ:
                _p1 = 130
                continue
            if SD1_[oSD1] == ZERO:
                _p1 = 160
                continue
            IGO = 120
            _p1 = 70
            continue
        if _p1 == 120:
            SD1_[oSD1] = SD1_[oSD1]*(GAM*GAM)
            SX1_[oSX1] = SX1_[oSX1]/GAM
            SH11 = SH11/GAM
            SH12 = SH12/GAM
            _p1 = 110
            continue
        if _p1 == 130:
            _p1 = 140
        if _p1 == 140:
            if not SD1_[oSD1] >= GAMSQ:
                _p1 = 160
                continue
            IGO = 150
            _p1 = 70
            continue
        if _p1 == 150:
            SD1_[oSD1] = SD1_[oSD1]/(GAM*GAM)
            SX1_[oSX1] = SX1_[oSX1]*GAM
            SH11 = SH11*GAM
            SH12 = SH12*GAM
            _p1 = 140
            continue
        if _p1 == 160:
            _p1 = 170
        if _p1 == 170:
            if not abs(SD2_[oSD2]) <= RGAMSQ:
                _p1 = 190
                continue
            if SD2_[oSD2] == ZERO:
                _p1 = 220
                continue
            IGO = 180
            _p1 = 70
            continue
        if _p1 == 180:
            SD2_[oSD2] = SD2_[oSD2]*(GAM*GAM)
            SH21 = SH21/GAM
            SH22 = SH22/GAM
            _p1 = 170
            continue
        if _p1 == 190:
            _p1 = 200
        if _p1 == 200:
            if not abs(SD2_[oSD2]) >= GAMSQ:
                _p1 = 220
                continue
            IGO = 210
            _p1 = 70
            continue
        if _p1 == 210:
            SD2_[oSD2] = SD2_[oSD2]/(GAM*GAM)
            SH21 = SH21*GAM
            SH22 = SH22*GAM
            _p1 = 200
            continue
        if _p1 == 220:
            _t2 = SFLAG
            if _t2 < 0:
                _p1 = 250
                continue
            if _t2 == 0:
                _p1 = 230
                continue
            _p1 = 240
            continue
        if _p1 == 230:
            SPARAM_[oSPARAM+3] = SH21
            SPARAM_[oSPARAM+4] = SH12
            SPARAM_[oSPARAM+1] = SFLAG
            return
        if _p1 == 240:
            SPARAM_[oSPARAM+2] = SH11
            SPARAM_[oSPARAM+5] = SH22
            SPARAM_[oSPARAM+1] = SFLAG
            return
        if _p1 == 250:
            SPARAM_[oSPARAM+2] = SH11
            SPARAM_[oSPARAM+3] = SH21
            SPARAM_[oSPARAM+4] = SH12
            SPARAM_[oSPARAM+5] = SH22
            SPARAM_[oSPARAM+1] = SFLAG
            return
        break
