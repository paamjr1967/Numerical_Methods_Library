def cuchk(_Y, _NZ, _ASCLE, _TOL):
    """Subsidiary to SERI, CUOIK, CUNK1, CUNK2, CUNI1, CUNI2 and CKSCL"""
    Y = _Y[0][_Y[1]]
    NZ_, oNZ = _NZ
    ASCLE = _ASCLE[0][_ASCLE[1]]
    TOL = _TOL[0][_TOL[1]]
    SS = ST = YR = YI = 0.0
    NZ_[oNZ] = 0
    YR = Y.real
    YI = Y.imag
    YR = abs(YR)
    YI = abs(YI)
    ST = min(YR, YI)
    if ST > ASCLE:
        return
    SS = max(YR, YI)
    ST = ST/TOL
    if SS < ST:
        NZ_[oNZ] = 1
    return
