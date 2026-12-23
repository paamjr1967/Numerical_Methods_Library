from .zabs import zabs

def zdiv(_AR, _AI, _BR, _BI, _CR, _CI):
    """Subsidiary to ZBESH, ZBESI, ZBESJ, ZBESK, ZBESY, ZAIRY and ZBIRY"""
    AR = _AR[0][_AR[1]]
    AI = _AI[0][_AI[1]]
    BR = _BR[0][_BR[1]]
    BI = _BI[0][_BI[1]]
    CR_, oCR = _CR
    CI_, oCI = _CI
    BM = CA = CB = CC = CD = 0.0
    BM = 1.0/zabs(_BR, _BI)
    CC = BR*BM
    CD = BI*BM
    CA = (AR*CC + AI*CD)*BM
    CB = (AI*CC - AR*CD)*BM
    CR_[oCR] = CA
    CI_[oCI] = CB
    return
