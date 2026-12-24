"""Error reporting of the translated GNU Scientific Library.

The original library calls an error handler that ends the program.  Here an error is stored in `messages`
and the routine returns its error code, or NaN, exactly as the original does when its handler is turned off."""
messages = []; _handler = None
TEXT = {0: 'success', -1: 'failure', -2: 'the iteration has not converged yet', 1: 'input domain error', 2: 'output range error', 3: 'invalid pointer', 4: 'invalid argument supplied by user', 5: 'generic failure', 6: 'factorization failed', 7: 'sanity check failed - shouldn\'t happen', 8: 'malloc failed', 9: 'problem with user-supplied function', 10: 'iterative process is out of control', 11: 'exceeded max number of iterations', 12: 'tried to divide by zero', 13: 'specified tolerance is invalid or theoretically unattainable', 14: 'failed to reach the specified tolerance', 15: 'underflow', 16: 'overflow', 17: 'loss of accuracy', 18: 'roundoff error', 19: 'matrix/vector sizes are not conformant', 20: 'matrix not square', 21: 'singularity or extremely bad function behavior detected', 22: 'integral or series is divergent', 23: 'the required feature is not supported by this hardware platform', 24: 'the requested feature is not (yet) implemented', 25: 'cache limit exceeded', 26: 'table limit exceeded', 27: 'iteration is not making progress towards solution', 28: 'jacobian evaluations are not improving the solution', 29: 'cannot reach the specified tolerance in F', 30: 'cannot reach the specified tolerance in X', 31: 'cannot reach the specified tolerance in gradient', 32: 'end of file'}
def gsl_strerror(code): return TEXT.get(code, 'unknown error code')
def gsl_error(reason, code):
    if _handler is not None: _handler(reason, '', 0, code); return
    messages.append((code, reason))
    if len(messages) > 200: del messages[:100]
def gsl_set_error_handler(h):
    global _handler
    o = _handler; _handler = h; return o
def gsl_set_error_handler_off(): return gsl_set_error_handler(None)
def gsl_stream_printf(label, file, line, reason): pass
def gsl_warning(reason, file, line, code): messages.append((code, reason))
def gsl_ieee_env_setup(): pass
def cblas_xerbla(p, rout, form, *a): gsl_error('Parameter %d to routine %s was incorrect' % (p, rout), 4)
