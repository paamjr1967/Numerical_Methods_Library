from .rand import rand

def rgauss(_XMEAN, _SD):
    """Generate a normally distributed (Gaussian) random number."""
    RGAUSS = 0.0
    XMEAN = _XMEAN[0][_XMEAN[1]]
    SD = _SD[0][_SD[1]]
    RGAUSS = -6.0
    for I in range(1, 13):
        RGAUSS = RGAUSS + rand(([0.0], 0))
    RGAUSS = XMEAN + SD*RGAUSS
    return RGAUSS
