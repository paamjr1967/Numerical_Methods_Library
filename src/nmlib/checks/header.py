from .._rt import _common, _io

C_COMBLA = _common('COMBLA', 7)
L = ['  SDOT', ' DSDOT', 'SDSDOT', '  DDOT', 'DQDOTI', 'DQDOTA', ' CDOTC', ' CDOTU', ' SAXPY', ' DAXPY', 
    ' CAXPY', ' SROTG', ' DROTG', '  SROT', '  DROT', 'SROTMG', 'DROTMG', ' SROTM', ' DROTM', ' SCOPY', 
    ' DCOPY', ' CCOPY', ' SSWAP', ' DSWAP', ' CSWAP', ' SNRM2', ' DNRM2', 'SCNRM2', ' SASUM', ' DASUM', 
    'SCASUM', ' SSCAL', ' DSCAL', ' CSCAL', 'CSSCAL', 'ISAMAX', 'IDAMAX', 'ICAMAX']

def header(_KPRINT):
    """Print header for BLAS quick checks."""
    KPRINT = _KPRINT[0][_KPRINT[1]]
    if KPRINT >= 2:
        _io.write(C_COMBLA[0], "' Test of subprogram number', I3, 2X, A", [C_COMBLA[1], L[C_COMBLA[1]-1]])
    return
