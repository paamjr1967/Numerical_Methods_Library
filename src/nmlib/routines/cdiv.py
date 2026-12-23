def cdiv(_AR, _AI, _BR, _BI, _CR, _CI):
    """Compute the complex quotient of two complex numbers."""
    AR = _AR[0][_AR[1]]
    AI = _AI[0][_AI[1]]
    BR = _BR[0][_BR[1]]
    BI = _BI[0][_BI[1]]
    CR_, oCR = _CR
    CI_, oCI = _CI
    S = ARS = AIS = BRS = BIS = 0.0
    S = abs(BR) + abs(BI)
    ARS = AR/S
    AIS = AI/S
    BRS = BR/S
    BIS = BI/S
    S = BRS*BRS + BIS*BIS
    CR_[oCR] = (ARS*BRS + AIS*BIS)/S
    CI_[oCI] = (AIS*BRS - ARS*BIS)/S
    return
