from .._rt import _common
from .dgbsl import dgbsl
from .dgesl import dgesl

C_DDEBD1 = _common('DDEBD1', 251)

def dslvs(_WM, _IWM, _X, _TEM):
    """Subsidiary to DDEBDF"""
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
            C_DDEBD1[238] = 0
            _t2 = C_DDEBD1[243]
            if _t2 == 1:
                _p1 = 10
                continue
            if _t2 == 2:
                _p1 = 10
                continue
            if _t2 == 3:
                _p1 = 20
                continue
            if _t2 == 4:
                _p1 = 70
                continue
            if _t2 == 5:
                _p1 = 70
                continue
            _p1 = 10
        if _p1 == 10:
            dgesl((WM_, oWM+3), (C_DDEBD1, 245), (C_DDEBD1, 245), (IWM_, oIWM+21), _X, ([0], 0))
            return
        if _p1 == 20:
            PHL0 = WM_[oWM+2]
            HL0 = C_DDEBD1[212]*C_DDEBD1[211]
            WM_[oWM+2] = HL0
            if HL0 != PHL0:
                R = HL0/PHL0
                for I in range(1, C_DDEBD1[245] + 1):
                    DI = 1.0 - R*(1.0 - 1.0/WM_[oWM+I+2])
                    if abs(DI) == 0.0:
                        C_DDEBD1[238] = -1
                        return
                    WM_[oWM+I+2] = 1.0/DI
            for I in range(1, C_DDEBD1[245] + 1):
                X_[oX+I] = WM_[oWM+I+2]*X_[oX+I]
            return
        if _p1 == 70:
            ML = IWM_[oIWM+1]
            MU = IWM_[oIWM+2]
            MEBAND = 2*ML + MU + 1
            dgbsl((WM_, oWM+3), ([MEBAND], 0), (C_DDEBD1, 245), ([ML], 0), ([MU], 0), (IWM_, oIWM+21), _X, ([0], 0))
            return
        break
