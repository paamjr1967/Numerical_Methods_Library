def zuchk(_YR, _YI, _NZ, _ASCLE, _TOL):
    """Subsidiary to SERI, ZUOIK, ZUNK1, ZUNK2, ZUNI1, ZUNI2 and ZKSCL"""
    YR = _YR[0][_YR[1]]
    YI = _YI[0][_YI[1]]
    NZ_, oNZ = _NZ
    ASCLE = _ASCLE[0][_ASCLE[1]]
    TOL = _TOL[0][_TOL[1]]
    SS = ST = WR = WI = 0.0
    NZ_[oNZ] = 0
    WR = abs(YR)
    WI = abs(YI)
    ST = min(WR, WI)
    if ST > ASCLE:
        return
    SS = max(WR, WI)
    ST = ST/TOL
    if SS < ST:
        NZ_[oNZ] = 1
    return
