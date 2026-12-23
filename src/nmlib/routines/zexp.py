from .._rt import cos, exp, sin

def zexp(_AR, _AI, _BR, _BI):
    """Subsidiary to ZBESH, ZBESI, ZBESJ, ZBESK, ZBESY, ZAIRY and ZBIRY"""
    AR = _AR[0][_AR[1]]
    AI = _AI[0][_AI[1]]
    BR_, oBR = _BR
    BI_, oBI = _BI
    ZM = CA = CB = 0.0
    ZM = exp(AR)
    CA = ZM*cos(AI)
    CB = ZM*sin(AI)
    BR_[oBR] = CA
    BI_[oBI] = CB
    return
