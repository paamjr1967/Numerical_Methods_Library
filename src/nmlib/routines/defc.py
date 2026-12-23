from .defcmn import defcmn

def defc(_NDATA, _XDATA, _YDATA, _SDDATA, _NORD, _NBKPT, _BKPT, _MDEIN, _MDEOUT, _COEFF, _LW, _W):
    """Fit a piecewise polynomial curve to discrete data. The piecewise polynomials are represented as B-splines. The fitting is done in a weighted least squares sense."""
    NDATA = _NDATA[0][_NDATA[1]]
    NORD = _NORD[0][_NORD[1]]
    NBKPT = _NBKPT[0][_NBKPT[1]]
    MDEIN = _MDEIN[0][_MDEIN[1]]
    MDEOUT_, oMDEOUT = _MDEOUT
    LW = _LW[0][_LW[1]]
    LBF = LBKPT = LG = LPTEMP = LWW = LXTEMP = MDG = MDW = 0
    XDATA_, oXDATA_ = _XDATA
    oXDATA = oXDATA_ - 1
    YDATA_, oYDATA_ = _YDATA
    oYDATA = oYDATA_ - 1
    SDDATA_, oSDDATA_ = _SDDATA
    oSDDATA = oSDDATA_ - 1
    BKPT_, oBKPT_ = _BKPT
    oBKPT = oBKPT_ - 1
    COEFF_, oCOEFF_ = _COEFF
    oCOEFF = oCOEFF_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    MDG = NBKPT + 1
    MDW = NBKPT - NORD + 3
    LWW = 1
    LG = LWW + MDW*(NORD + 1)
    LXTEMP = LG + MDG*(NORD + 1)
    LPTEMP = LXTEMP + max(NDATA, NBKPT)
    LBKPT = LPTEMP + max(NDATA, NBKPT)
    LBF = LBKPT + NBKPT
    defcmn(_NDATA, _XDATA, _YDATA, _SDDATA, _NORD, _NBKPT, _BKPT, _MDEIN, _MDEOUT, _COEFF, (W_, oW+LBF), (W_, oW+LXTEMP), (W_, oW+LPTEMP), (W_, oW+LBKPT), (W_, oW+LG), ([MDG], 0), (W_, oW+LWW), ([MDW], 0), _LW)
    return
