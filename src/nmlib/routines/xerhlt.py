from .._rt import LibraryError

def xerhlt(_MESSG):
    """Abort program execution after a fatal error."""
    raise LibraryError(_MESSG[0][_MESSG[1]].strip())
