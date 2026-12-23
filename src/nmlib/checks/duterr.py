from .._rt import _io

def duterr(_METHOD, _IERR, _IOUT, _NFAIL, _ISTDO, _ITER, _ERR):
    """Output error messages for the SLAP Quick Check."""
    METHOD = _METHOD[0][_METHOD[1]]
    IERR = _IERR[0][_IERR[1]]
    IOUT = _IOUT[0][_IOUT[1]]
    NFAIL_, oNFAIL = _NFAIL
    ISTDO = _ISTDO[0][_ISTDO[1]]
    ITER = _ITER[0][_ITER[1]]
    ERR = _ERR[0][_ERR[1]]
    if IERR != 0:
        NFAIL_[oNFAIL] = NFAIL_[oNFAIL] + 1
    if IOUT == 1 and IERR != 0:
        _io.write(ISTDO, "1X,A6,' : **** FAILURE ****'", [METHOD])
    if IOUT == 2:
        if IERR == 0:
            _io.write(ISTDO, "1X,A6,' : **** PASSED  ****'", [METHOD])
        else:
            _io.write(ISTDO, "' **************** WARNING ***********************'/              ' **** ',A6,' Quick Test FAILED: IERR = ',I5,' ****'/             ' **************** WARNING ***********************'/              ' Iteration Count = ',I3,' Stop Test = ',1P,D12.6", [METHOD, IERR, ITER, ERR])
    if IOUT >= 3:
        if IERR == 0:
            _io.write(ISTDO, "' ***************** PASSED ***********************'/              ' **** ',A6,' Quick Test PASSED: IERR = ',I5,' ****'/             ' ***************** PASSED ***********************'/              ' Iteration Count = ',I3,' Stop Test = ',1P,D12.6", [METHOD, IERR, ITER, ERR])
        else:
            _io.write(ISTDO, "' **************** WARNING ***********************'/              ' **** ',A6,' Quick Test FAILED: IERR = ',I5,' ****'/             ' **************** WARNING ***********************'/              ' Iteration Count = ',I3,' Stop Test = ',1P,D12.6", [METHOD, IERR, ITER, ERR])
    return
