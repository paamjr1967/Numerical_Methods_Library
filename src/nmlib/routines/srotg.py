from .._rt import sqrt

def srotg(_SA, _SB, _SC, _SS):
    """Construct a plane Givens rotation."""
    SA_, oSA = _SA
    SB_, oSB = _SB
    SC_, oSC = _SC
    SS_, oSS = _SS
    U = V = R = 0.0
    if abs(SA_[oSA]) <= abs(SB_[oSB]):
        if SB_[oSB] == 0.0:
            SC_[oSC] = 1.0
            SS_[oSS] = 0.0
            return
        U = SB_[oSB] + SB_[oSB]
        V = SA_[oSA]/U
        SA_[oSA] = sqrt(0.25 + V*V)*U
        SS_[oSS] = SB_[oSB]/SA_[oSA]
        SC_[oSC] = V*(SS_[oSS] + SS_[oSS])
        if SC_[oSC] == 0.0:
            SB_[oSB] = 1.0
            return
        SB_[oSB] = 1.0/SC_[oSC]
        return
    U = SA_[oSA] + SA_[oSA]
    V = SB_[oSB]/U
    R = sqrt(0.25 + V*V)*U
    SC_[oSC] = SA_[oSA]/R
    SS_[oSS] = V*(SC_[oSC] + SC_[oSC])
    SB_[oSB] = SS_[oSS]
    SA_[oSA] = R
    return
