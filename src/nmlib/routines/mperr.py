from .._rt import _common, _stop
from .xermsg import xermsg

C_MPCOM = _common('MPCOM', 35)

def mperr():
    """Subsidiary to DQDOTA and DQDOTI"""
    xermsg((['SLATEC'], 0), (['MPERR'], 0), ([' *** EXECUTION TERMINATED BY CALL TO MPERR' + ' IN MP VERSION 770217 ***'], 0), ([1], 0), ([2], 0))
    _stop('MPERR')
