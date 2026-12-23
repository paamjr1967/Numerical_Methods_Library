def zmlt(_AR, _AI, _BR, _BI, _CR, _CI):
    """Subsidiary to ZBESH, ZBESI, ZBESJ, ZBESK, ZBESY, ZAIRY and ZBIRY"""
    AR = _AR[0][_AR[1]]
    AI = _AI[0][_AI[1]]
    BR = _BR[0][_BR[1]]
    BI = _BI[0][_BI[1]]
    CR_, oCR = _CR
    CI_, oCI = _CI
    CA = CB = 0.0
    CA = AR*BR - AI*BI
    CB = AR*BI + AI*BR
    CR_[oCR] = CA
    CI_[oCI] = CB
    return
