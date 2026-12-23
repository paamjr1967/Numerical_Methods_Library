from .._rt import _common, _drange
from .sgbfa import sgbfa
from .sgefa import sgefa
from .vnwrms import vnwrms

C_DEBDF1 = _common('DEBDF1', 251)

def pjac(_NEQ, _Y, _YH, _NYH, _EWT, _FTEM, _SAVF, _WM, _IWM, _F, _JAC, _RPAR, _IPAR):
    """Subsidiary to DEBDF"""
    NEQ = _NEQ[0][_NEQ[1]]
    NYH = _NYH[0][_NYH[1]]
    MEBAND_ = [0]
    I = I1 = I2 = II = J = J1 = JJ = LENP = MBA = MBAND = MEB1 = ML = 0
    ML3 = MU = 0
    CON = DI = FAC = HL0 = R = R0 = SRUR = YI = YJ = YJJ = 0.0
    Y_, oY_ = _Y
    oY = oY_ - 1
    YH_, oYH_ = _YH
    s1YH = NYH
    oYH = oYH_ - s1YH - 1
    EWT_, oEWT_ = _EWT
    oEWT = oEWT_ - 1
    FTEM_, oFTEM_ = _FTEM
    oFTEM = oFTEM_ - 1
    SAVF_, oSAVF_ = _SAVF
    oSAVF = oSAVF_ - 1
    WM_, oWM_ = _WM
    oWM = oWM_ - 1
    IWM_, oIWM_ = _IWM
    oIWM = oIWM_ - 1
    RPAR_, oRPAR_ = _RPAR
    oRPAR = oRPAR_ - 1
    IPAR_, oIPAR_ = _IPAR
    oIPAR = oIPAR_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            C_DEBDF1[249] = C_DEBDF1[249] + 1
            HL0 = C_DEBDF1[212]*C_DEBDF1[211]
            _t2 = C_DEBDF1[243]
            if _t2 == 1:
                _p1 = 100
                continue
            if _t2 == 2:
                _p1 = 200
                continue
            if _t2 == 3:
                _p1 = 300
                continue
            if _t2 == 4:
                _p1 = 400
                continue
            if _t2 == 5:
                _p1 = 500
                continue
            _p1 = 100
        if _p1 == 100:
            LENP = C_DEBDF1[245]*C_DEBDF1[245]
            for I in range(1, LENP + 1):
                WM_[oWM+I+2] = 0.0
            _JAC((C_DEBDF1, 216), _Y, (WM_, oWM+3), (C_DEBDF1, 245), _RPAR, _IPAR)
            CON = -HL0
            for I in range(1, LENP + 1):
                WM_[oWM+I+2] = WM_[oWM+I+2]*CON
            _p1 = 240
            continue
        if _p1 == 200:
            FAC = vnwrms((C_DEBDF1, 245), _SAVF, _EWT)
            R0 = 1000.0*abs(C_DEBDF1[212])*C_DEBDF1[217]*C_DEBDF1[245]*FAC
            if R0 == 0.0:
                R0 = 1.0
            SRUR = WM_[oWM+1]
            J1 = 2
            _r3 = range(1, C_DEBDF1[245] + 1)
            for J in _r3:
                YJ = Y_[oY+J]
                R = max(SRUR*abs(YJ), R0*EWT_[oEWT+J])
                Y_[oY+J] = Y_[oY+J] + R
                FAC = -(HL0/R)
                _F((C_DEBDF1, 216), _Y, _FTEM, _RPAR, _IPAR)
                for I in range(1, C_DEBDF1[245] + 1):
                    WM_[oWM+I + J1] = (FTEM_[oFTEM+I] - SAVF_[oSAVF+I])*FAC
                Y_[oY+J] = YJ
                J1 = J1 + C_DEBDF1[245]
            else: J = _r3.start + len(_r3)*_r3.step
            C_DEBDF1[248] = C_DEBDF1[248] + C_DEBDF1[245]
            _p1 = 240
        if _p1 == 240:
            J = 3
            for I in range(1, C_DEBDF1[245] + 1):
                WM_[oWM+J] = WM_[oWM+J] + 1.0
                J = J + (C_DEBDF1[245] + 1)
            sgefa((WM_, oWM+3), (C_DEBDF1, 245), (C_DEBDF1, 245), (IWM_, oIWM+21), (C_DEBDF1, 238))
            return
        if _p1 == 300:
            WM_[oWM+2] = HL0
            C_DEBDF1[238] = 0
            R = C_DEBDF1[211]*0.1
            for I in range(1, C_DEBDF1[245] + 1):
                Y_[oY+I] = Y_[oY+I] + R*(C_DEBDF1[212]*SAVF_[oSAVF+I] - YH_[oYH+I+2*s1YH])
            _F((C_DEBDF1, 216), _Y, (WM_, oWM+3), _RPAR, _IPAR)
            C_DEBDF1[248] = C_DEBDF1[248] + 1
            for I in range(1, C_DEBDF1[245] + 1):
                R0 = C_DEBDF1[212]*SAVF_[oSAVF+I] - YH_[oYH+I+2*s1YH]
                DI = 0.1*R0 - C_DEBDF1[212]*(WM_[oWM+I+2] - SAVF_[oSAVF+I])
                WM_[oWM+I+2] = 1.0
                if not abs(R0) < C_DEBDF1[217]*EWT_[oEWT+I]:
                    if abs(DI) == 0.0:
                        C_DEBDF1[238] = -1
                        return
                    WM_[oWM+I+2] = 0.1*R0/DI
            return
        if _p1 == 400:
            ML = IWM_[oIWM+1]
            MU = IWM_[oIWM+2]
            ML3 = 3
            MBAND = ML + MU + 1
            MEBAND_[0] = MBAND + ML
            LENP = MEBAND_[0]*C_DEBDF1[245]
            for I in range(1, LENP + 1):
                WM_[oWM+I+2] = 0.0
            _JAC((C_DEBDF1, 216), _Y, (WM_, oWM+ML3), (MEBAND_, 0), _RPAR, _IPAR)
            CON = -HL0
            for I in range(1, LENP + 1):
                WM_[oWM+I+2] = WM_[oWM+I+2]*CON
            _p1 = 570
            continue
        if _p1 == 500:
            ML = IWM_[oIWM+1]
            MU = IWM_[oIWM+2]
            MBAND = ML + MU + 1
            MBA = min(MBAND, C_DEBDF1[245])
            MEBAND_[0] = MBAND + ML
            MEB1 = MEBAND_[0] - 1
            SRUR = WM_[oWM+1]
            FAC = vnwrms((C_DEBDF1, 245), _SAVF, _EWT)
            R0 = 1000.0*abs(C_DEBDF1[212])*C_DEBDF1[217]*C_DEBDF1[245]*FAC
            if R0 == 0.0:
                R0 = 1.0
            _r4 = range(1, MBA + 1)
            for J in _r4:
                for I in _drange(J, C_DEBDF1[245], MBAND):
                    YI = Y_[oY+I]
                    R = max(SRUR*abs(YI), R0*EWT_[oEWT+I])
                    Y_[oY+I] = Y_[oY+I] + R
                _F((C_DEBDF1, 216), _Y, _FTEM, _RPAR, _IPAR)
                for JJ in _drange(J, C_DEBDF1[245], MBAND):
                    Y_[oY+JJ] = YH_[oYH+JJ+s1YH]
                    YJJ = Y_[oY+JJ]
                    R = max(SRUR*abs(YJJ), R0*EWT_[oEWT+JJ])
                    FAC = -(HL0/R)
                    I1 = max(JJ - MU, 1)
                    I2 = min(JJ + ML, C_DEBDF1[245])
                    II = JJ*MEB1 - ML + 2
                    for I in range(I1, I2 + 1):
                        WM_[oWM+II + I] = (FTEM_[oFTEM+I] - SAVF_[oSAVF+I])*FAC
            else: J = _r4.start + len(_r4)*_r4.step
            C_DEBDF1[248] = C_DEBDF1[248] + MBA
            _p1 = 570
        if _p1 == 570:
            II = MBAND + 2
            for I in range(1, C_DEBDF1[245] + 1):
                WM_[oWM+II] = WM_[oWM+II] + 1.0
                II = II + MEBAND_[0]
            sgbfa((WM_, oWM+3), (MEBAND_, 0), (C_DEBDF1, 245), ([ML], 0), ([MU], 0), (IWM_, oIWM+21), (C_DEBDF1, 238))
            return
        break
