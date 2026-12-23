from .._rt import log
from .d1mach import d1mach
from .xermsg import xermsg

def dgamlm(_XMIN, _XMAX):
    """Compute the minimum and maximum bounds for the argument in the Gamma function."""
    XMIN_, oXMIN = _XMIN
    XMAX_, oXMAX = _XMAX
    ALNBIG = ALNSML = XLN = XOLD = 0.0
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            ALNSML = log(d1mach(([1], 0)))
            XMIN_[oXMIN] = -ALNSML
            for I in range(1, 11):
                XOLD = XMIN_[oXMIN]
                XLN = log(XMIN_[oXMIN])
                XMIN_[oXMIN] = XMIN_[oXMIN] - XMIN_[oXMIN]*((XMIN_[oXMIN] + 0.5)*XLN - XMIN_[oXMIN] - 0.2258 + ALNSML)/(XMIN_[oXMIN]*XLN + 0.5)
                if abs(XMIN_[oXMIN] - XOLD) < 0.005:
                    _p1 = 20
                    _j = 20
                    break
            if _j:
                _j = 0; continue
            xermsg((['SLATEC'], 0), (['DGAMLM'], 0), (['UNABLE TO FIND XMIN'], 0), ([1], 0), ([2], 0))
            _p1 = 20
        if _p1 == 20:
            XMIN_[oXMIN] = -XMIN_[oXMIN] + 0.01
            ALNBIG = log(d1mach(([2], 0)))
            XMAX_[oXMAX] = ALNBIG
            for I in range(1, 11):
                XOLD = XMAX_[oXMAX]
                XLN = log(XMAX_[oXMAX])
                XMAX_[oXMAX] = XMAX_[oXMAX] - XMAX_[oXMAX]*((XMAX_[oXMAX] - 0.5)*XLN - XMAX_[oXMAX] + 0.9189 - ALNBIG)/(XMAX_[oXMAX]*XLN - 0.5)
                if abs(XMAX_[oXMAX] - XOLD) < 0.005:
                    XMAX_[oXMAX] = XMAX_[oXMAX] - 0.01
                    XMIN_[oXMIN] = max(XMIN_[oXMIN], -XMAX_[oXMAX] + 1.0)
                    return
            xermsg((['SLATEC'], 0), (['DGAMLM'], 0), (['UNABLE TO FIND XMAX'], 0), ([2], 0), ([2], 0))
            XMAX_[oXMAX] = XMAX_[oXMAX] - 0.01
            XMIN_[oXMIN] = max(XMIN_[oXMIN], -XMAX_[oXMAX] + 1.0)
            return
        break
