from .._rt import atan, log
from .zabs import zabs

DPI = 3.141592653589793
DHPI = 1.5707963267948966

def zlog(_AR, _AI, _BR, _BI, _IERR):
    """Subsidiary to ZBESH, ZBESI, ZBESJ, ZBESK, ZBESY, ZAIRY and ZBIRY"""
    AR = _AR[0][_AR[1]]
    AI = _AI[0][_AI[1]]
    BR_, oBR = _BR
    BI_, oBI = _BI
    IERR_, oIERR = _IERR
    ZM = DTHETA = 0.0
    IERR_[oIERR] = 0
    if AR == 0.0:
        if AI == 0.0:
            IERR_[oIERR] = 1
            return
        BI_[oBI] = DHPI
        BR_[oBR] = log(abs(AI))
        if AI < 0.0:
            BI_[oBI] = -BI_[oBI]
        return
    if AI == 0.0:
        if AR > 0.0:
            BR_[oBR] = log(AR)
            BI_[oBI] = 0.0
            return
        BR_[oBR] = log(abs(AR))
        BI_[oBI] = DPI
        return
    DTHETA = atan(AI/AR)
    if not DTHETA <= 0.0:
        if AR < 0.0:
            DTHETA = DTHETA - DPI
    else:
        if AR < 0.0:
            DTHETA = DTHETA + DPI
    ZM = zabs(_AR, _AI)
    BR_[oBR] = log(ZM)
    BI_[oBI] = DTHETA
    return
