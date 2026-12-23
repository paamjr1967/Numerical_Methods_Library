from .dfcmn import dfcmn

def dfc(_NDATA, _XDATA, _YDATA, _SDDATA, _NORD, _NBKPT, _BKPT, _NCONST, _XCONST, _YCONST, _NDERIV, _MODE, _COEFF, _W, _IW):
    """Fit a piecewise polynomial curve to discrete data. The piecewise polynomials are represented as B-splines. The fitting is done in a weighted least squares sense. Equality and inequality constraints can be imposed on the fitted curve."""
    NDATA = _NDATA[0][_NDATA[1]]
    NORD = _NORD[0][_NORD[1]]
    NBKPT = _NBKPT[0][_NBKPT[1]]
    NCONST = _NCONST[0][_NCONST[1]]
    MODE_, oMODE = _MODE
    I1 = I2 = I3 = I4 = I5 = I6 = I7 = MDG = MDW = 0
    XDATA_, oXDATA_ = _XDATA
    oXDATA = oXDATA_ - 1
    YDATA_, oYDATA_ = _YDATA
    oYDATA = oYDATA_ - 1
    SDDATA_, oSDDATA_ = _SDDATA
    oSDDATA = oSDDATA_ - 1
    BKPT_, oBKPT_ = _BKPT
    oBKPT = oBKPT_ - 1
    XCONST_, oXCONST_ = _XCONST
    oXCONST = oXCONST_ - 1
    YCONST_, oYCONST_ = _YCONST
    oYCONST = oYCONST_ - 1
    NDERIV_, oNDERIV_ = _NDERIV
    oNDERIV = oNDERIV_ - 1
    COEFF_, oCOEFF_ = _COEFF
    oCOEFF = oCOEFF_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    IW_, oIW_ = _IW
    oIW = oIW_ - 1
    MDG = NBKPT - NORD + 3
    MDW = NBKPT - NORD + 1 + NCONST
    I1 = 1
    I2 = I1 + MDG*(NORD + 1)
    I3 = I2 + max(NDATA, NBKPT)
    I4 = I3 + max(NDATA, NBKPT)
    I5 = I4 + NBKPT
    I6 = I5 + NORD*NORD
    I7 = I6 + MDW*(NBKPT - NORD + 1)
    dfcmn(_NDATA, _XDATA, _YDATA, _SDDATA, _NORD, _NBKPT, _BKPT, _NCONST, _XCONST, _YCONST, _NDERIV, _MODE, _COEFF, (W_, oW+I5), (W_, oW+I2), (W_, oW+I3), (W_, oW+I4), (W_, oW+I1), ([MDG], 0), (W_, oW+I6), ([MDW], 0), (W_, oW+I7), _IW)
    return
