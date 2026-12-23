from .._rt import atan, cos, sin, sqrt
from .zabs import zabs

DPI = 3.141592653589793
DRT = 0.7071067811865476

def zsqrt(_AR, _AI, _BR, _BI):
    """Subsidiary to ZBESH, ZBESI, ZBESJ, ZBESK, ZBESY, ZAIRY and ZBIRY"""
    AR = _AR[0][_AR[1]]
    AI = _AI[0][_AI[1]]
    BR_, oBR = _BR
    BI_, oBI = _BI
    ZM = DTHETA = 0.0
    ZM = zabs(_AR, _AI)
    ZM = sqrt(ZM)
    if AR == 0.0:
        if AI > 0.0:
            BR_[oBR] = ZM*DRT
            BI_[oBI] = ZM*DRT
            return
        if AI < 0.0:
            BR_[oBR] = ZM*DRT
            BI_[oBI] = -(ZM*DRT)
            return
        BR_[oBR] = 0.0
        BI_[oBI] = 0.0
        return
    if AI == 0.0:
        if AR > 0.0:
            BR_[oBR] = sqrt(AR)
            BI_[oBI] = 0.0
            return
        BR_[oBR] = 0.0
        BI_[oBI] = sqrt(abs(AR))
        return
    DTHETA = atan(AI/AR)
    if not DTHETA <= 0.0:
        if AR < 0.0:
            DTHETA = DTHETA - DPI
    else:
        if AR < 0.0:
            DTHETA = DTHETA + DPI
    DTHETA = DTHETA*0.5
    BR_[oBR] = ZM*cos(DTHETA)
    BI_[oBI] = ZM*sin(DTHETA)
    return
