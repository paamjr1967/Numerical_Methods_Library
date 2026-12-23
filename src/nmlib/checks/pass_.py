from .._rt import _io

def pass_(_LUN, _ICNT, _ITEST):
    """Print a PASS/FAIL message for a particular quick check test."""
    LUN = _LUN[0][_LUN[1]]
    ICNT = _ICNT[0][_ICNT[1]]
    ITEST = _ITEST[0][_ITEST[1]]
    if ITEST != 0:
        _io.write(LUN, "/ ' TEST NUMBER', I5, ' PASSED'", [ICNT])
    else:
        _io.write(LUN, "/ ' *****TEST NUMBER' ,I5, ' FAILED**********'", [ICNT])
    return
