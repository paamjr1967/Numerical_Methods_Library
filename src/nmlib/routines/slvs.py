from .._rt import _common
from .sgbsl import sgbsl
from .sgesl import sgesl

C_DEBDF1 = _common('DEBDF1', 251)

def slvs(_WM, _IWM, _X, _TEM):
    """Subsidiary to DEBDF"""
    I = MEBAND = ML = MU = 0
    DI = HL0 = PHL0 = R = 0.0
    WM_, oWM_ = _WM
    oWM = oWM_ - 1
    IWM_, oIWM_ = _IWM
    oIWM = oIWM_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    TEM_, oTEM_ = _TEM
    oTEM = oTEM_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            C_DEBDF1[238] = 0
            _t2 = C_DEBDF1[243]
            if _t2 == 1:
                _p1 = 100
                continue
            if _t2 == 2:
                _p1 = 100
                continue
            if _t2 == 3:
                _p1 = 300
                continue
            if _t2 == 4:
                _p1 = 400
                continue
            if _t2 == 5:
                _p1 = 400
                continue
            _p1 = 100
        if _p1 == 100:
            sgesl((WM_, oWM+3), (C_DEBDF1, 245), (C_DEBDF1, 245), (IWM_, oIWM+21), _X, ([0], 0))
            return
        if _p1 == 300:
            PHL0 = WM_[oWM+2]
            HL0 = C_DEBDF1[212]*C_DEBDF1[211]
            WM_[oWM+2] = HL0
            if HL0 != PHL0:
                R = HL0/PHL0
                for I in range(1, C_DEBDF1[245] + 1):
                    DI = 1.0 - R*(1.0 - 1.0/WM_[oWM+I+2])
                    if abs(DI) == 0.0:
                        C_DEBDF1[238] = -1
                        return
                    WM_[oWM+I+2] = 1.0/DI
            for I in range(1, C_DEBDF1[245] + 1):
                X_[oX+I] = WM_[oWM+I+2]*X_[oX+I]
            return
        if _p1 == 400:
            ML = IWM_[oIWM+1]
            MU = IWM_[oIWM+2]
            MEBAND = 2*ML + MU + 1
            sgbsl((WM_, oWM+3), ([MEBAND], 0), (C_DEBDF1, 245), ([ML], 0), ([MU], 0), (IWM_, oIWM+21), _X, ([0], 0))
            return
        break
