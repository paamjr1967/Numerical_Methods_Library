from .icopy import icopy

def i1merg(_ICOS, _I1, _M1, _I2, _M2, _I3):
    """Merge two strings of ascending integers."""
    I1 = _I1[0][_I1[1]]
    M1 = _M1[0][_M1[1]]
    I2 = _I2[0][_I2[1]]
    M2 = _M2[0][_M2[1]]
    I3 = _I3[0][_I3[1]]
    J1 = J2 = J3 = 0
    ICOS_, oICOS_ = _ICOS
    oICOS = oICOS_ - 1
    if M1 == 0 and M2 == 0:
        return
    if M1 == 0 and M2 != 0:
        icopy(_M2, (ICOS_, oICOS+I2+1), ([1], 0), (ICOS_, oICOS+I3+1), ([1], 0))
        return
    if M1 != 0 and M2 == 0:
        icopy(_M1, (ICOS_, oICOS+I1+1), ([1], 0), (ICOS_, oICOS+I3+1), ([1], 0))
        return
    J1 = 1
    J2 = 1
    J3 = 1
    while True:
        if ICOS_[oICOS+I1 + J1] <= ICOS_[oICOS+I2 + J2]:
            ICOS_[oICOS+I3 + J3] = ICOS_[oICOS+I1 + J1]
            J1 = J1 + 1
            if J1 > M1:
                icopy(([M2 - J2 + 1], 0), (ICOS_, oICOS+I2 + J2), ([1], 0), (ICOS_, oICOS+I3 + J3+1), ([1], 0))
                return
        else:
            ICOS_[oICOS+I3 + J3] = ICOS_[oICOS+I2 + J2]
            J2 = J2 + 1
            if J2 > M2:
                icopy(([M1 - J1 + 1], 0), (ICOS_, oICOS+I1 + J1), ([1], 0), (ICOS_, oICOS+I3 + J3+1), ([1], 0))
                return
        J3 = J3 + 1
        continue
