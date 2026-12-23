from .sgbsl import sgbsl
from .sgesl import sgesl

def sdaslv(_NEQ, _DELTA, _WM, _IWM):
    """Linear system solver for SDASSL."""
    NEQ = _NEQ[0][_NEQ[1]]
    MEBAND = MTYPE = 0
    DELTA_, oDELTA_ = _DELTA
    oDELTA = oDELTA_ - 1
    WM_, oWM_ = _WM
    oWM = oWM_ - 1
    IWM_, oIWM_ = _IWM
    oIWM = oIWM_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            MTYPE = IWM_[oIWM+4]
            _t2 = MTYPE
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
            sgesl((WM_, oWM+1), _NEQ, _NEQ, (IWM_, oIWM+21), _DELTA, ([0], 0))
            return
        if _p1 == 300:
            return
        if _p1 == 400:
            MEBAND = 2*IWM_[oIWM+1] + IWM_[oIWM+2] + 1
            sgbsl((WM_, oWM+1), ([MEBAND], 0), _NEQ, (IWM_, oIWM+1), (IWM_, oIWM+2), (IWM_, oIWM+21), _DELTA, ([0], 0))
            return
        break
