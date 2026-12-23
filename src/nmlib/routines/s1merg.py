from .scopy import scopy

def s1merg(_TCOS, _I1, _M1, _I2, _M2, _I3):
    """Merge two strings of ascending real numbers."""
    I1 = _I1[0][_I1[1]]
    M1 = _M1[0][_M1[1]]
    I2 = _I2[0][_I2[1]]
    M2 = _M2[0][_M2[1]]
    I3 = _I3[0][_I3[1]]
    J1 = J2 = J3 = 0
    TCOS_, oTCOS_ = _TCOS
    oTCOS = oTCOS_ - 1
    if M1 == 0 and M2 == 0:
        return
    if M1 == 0 and M2 != 0:
        scopy(_M2, (TCOS_, oTCOS+I2+1), ([1], 0), (TCOS_, oTCOS+I3+1), ([1], 0))
        return
    if M1 != 0 and M2 == 0:
        scopy(_M1, (TCOS_, oTCOS+I1+1), ([1], 0), (TCOS_, oTCOS+I3+1), ([1], 0))
        return
    J1 = 1
    J2 = 1
    J3 = 1
    while True:
        if TCOS_[oTCOS+I1 + J1] <= TCOS_[oTCOS+I2 + J2]:
            TCOS_[oTCOS+I3 + J3] = TCOS_[oTCOS+I1 + J1]
            J1 = J1 + 1
            if J1 > M1:
                scopy(([M2 - J2 + 1], 0), (TCOS_, oTCOS+I2 + J2), ([1], 0), (TCOS_, oTCOS+I3 + J3+1), ([1], 0))
                return
        else:
            TCOS_[oTCOS+I3 + J3] = TCOS_[oTCOS+I2 + J2]
            J2 = J2 + 1
            if J2 > M2:
                scopy(([M1 - J1 + 1], 0), (TCOS_, oTCOS+I1 + J1), ([1], 0), (TCOS_, oTCOS+I3 + J3+1), ([1], 0))
                return
        J3 = J3 + 1
        continue
