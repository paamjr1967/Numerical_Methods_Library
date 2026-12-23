from .xermsg import xermsg

def initds(_OS, _NOS, _ETA):
    """Determine the number of terms needed in an orthogonal polynomial series so that it meets a specified accuracy."""
    INITDS = 0
    NOS = _NOS[0][_NOS[1]]
    ETA = _ETA[0][_ETA[1]]
    ERR = 0.0
    II = I = 0
    OS_, oOS_ = _OS
    oOS = oOS_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if NOS < 1:
                xermsg((['SLATEC'], 0), (['INITDS'], 0), (['Number of coefficients is less than 1'], 0), ([2], 0), ([1], 0))
            ERR = 0.0
            for II in range(1, NOS + 1):
                I = NOS + 1 - II
                ERR = ERR + abs(OS_[oOS+I])
                if ERR > ETA:
                    _p1 = 20
                    _j = 20
                    break
            if _j:
                _j = 0; continue
            _p1 = 20
        if _p1 == 20:
            if I == NOS:
                xermsg((['SLATEC'], 0), (['INITDS'], 0), (['Chebyshev series too short for specified accuracy'], 0), ([1], 0), ([1], 0))
            INITDS = I
            return INITDS
        break
    return INITDS
