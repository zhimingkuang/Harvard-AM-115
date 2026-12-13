"""CompEcon in Python: the toolbox routines from CompEcon_python.ipynb as an importable module.

A Python/NumPy port of the CompEcon MATLAB toolbox (Miranda & Fackler, Applied Computational
Economics and Finance, MIT Press 2002). The code is copied unchanged from the code cells of
sections 1-7 of CompEcon_python.ipynb; see that notebook for the documentation, the demos and the
conventions that differ from MATLAB (0-based indices, gridmake ordering, model functions as
Python callables, options as keyword arguments).

Usage, as in the AM 115 model notebooks:

    from compecon import *

The module needs only numpy, scipy and matplotlib.
"""

import warnings
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.linalg as la
from scipy.special import gammaln, roots_jacobi, roots_genlaguerre
import matplotlib.pyplot as plt

EPS = np.finfo(float).eps


# ==============================================================================================
# 1. Utilities
# ==============================================================================================

def gridmake(*arrays):
    """GRIDMAKE  Cartesian product of grids, first argument varying fastest.

    Each argument is a vector (one coordinate) or a 2-D array (rows are points).
    A single list/tuple argument is expanded, mirroring gridmake({x1,x2,...}).
    Returns an (N x d) array.
    """
    if len(arrays) == 1 and isinstance(arrays[0], (list, tuple)):
        arrays = tuple(arrays[0])
    Z = None
    for a in arrays:
        a = np.asarray(a, dtype=float)
        if a.ndim == 1:
            a = a[:, None]
        if Z is None:
            Z = a
            continue
        m, n = Z.shape[0], a.shape[0]
        Z = np.hstack([np.tile(Z, (n, 1)), np.repeat(a, m, axis=0)])
    return Z


def _as2d(a):
    """Column vector -> (n x 1) array; 2-D arrays unchanged."""
    a = np.asarray(a, dtype=float)
    return a.reshape(-1, 1) if a.ndim <= 1 else a


def _gridsplit(A, B):
    """[AA,BB] = gridmake(A,B) for 2-D arrays: returns the two blocks separately."""
    A, B = _as2d(A), _as2d(B)
    m, n = A.shape[0], B.shape[0]
    return np.tile(A, (n, 1)), np.repeat(B, m, axis=0)


def lookup(tabvals, x, endadj=0):
    """LOOKUP  Table lookup (MATLAB semantics, returns 1-based positions).

    ind[i] = number of table entries <= x[i], i.e. the 1-based index of the
    largest tabvals entry not exceeding x[i] (0 if x[i] < tabvals[0]).
    endadj = 1 : values below tabvals[0] map to the last index equal to tabvals[0]
    endadj = 2 : values at/above the last distinct value map below the repeated end values
    endadj = 3 : both adjustments.
    """
    tab = np.asarray(tabvals, dtype=float).ravel()
    xx = np.asarray(x, dtype=float)
    m = tab.size
    if endadj >= 2:
        m = m - np.sum(tab == tab[-1])
    ind = np.searchsorted(tab[:m], xx, side='right')
    if endadj in (1, 3):
        ind = np.where(ind == 0, np.sum(tab == tab[0]), ind)
    return ind


def getindex(s, S):
    """GETINDEX  Index (0-based) of the row of S closest (L1 norm) to each row of s."""
    S = np.asarray(S, float)
    if S.ndim == 1:
        S = S[:, None]
    s = np.asarray(s, float)
    if s.ndim <= 1:
        s = s.reshape(-1, S.shape[1])
    dist = np.abs(s[:, None, :] - S[None, :, :]).sum(axis=2)
    i = dist.argmin(axis=1)
    return i if i.size > 1 else int(i[0])


def nodeunif(n, a, b):
    """NODEUNIF  Uniform nodes. Returns (x, xcoord); x is a grid for d>1."""
    n, a, b = np.atleast_1d(n), np.atleast_1d(a).astype(float), np.atleast_1d(b).astype(float)
    if n.size == 1:
        x = np.linspace(a[0], b[0], int(n[0]))
        return x, x
    xcoord = [np.linspace(a[k], b[k], int(n[k])) for k in range(n.size)]
    return gridmake(xcoord), xcoord


def ckron(mats, invert=False):
    """CKRON  Repeated Kronecker product kron(b[0], b[1], ...)."""
    z = None
    for b in mats:
        b = _as2d(b)
        if invert:
            b = np.linalg.inv(b)
        z = b if z is None else np.kron(z, b)
    return z


def dprod(A, B):
    """DPROD  Row-wise Kronecker product: row i is kron(A[i,:], B[i,:])."""
    if not sp.issparse(A) and not sp.issparse(B):
        A, B = np.asarray(A), np.asarray(B)
        return (A[:, :, None] * B[:, None, :]).reshape(A.shape[0], -1)
    A, B = sp.csr_matrix(A), sp.csr_matrix(B)
    A.eliminate_zeros(); B.eliminate_zeros()
    m, nb = A.shape[0], B.shape[1]
    ra, rb = np.diff(A.indptr), np.diff(B.indptr)
    rowA = np.repeat(np.arange(m), ra)                       # row of each stored entry of A
    counts = rb[rowA]                                        # B entries paired with each A entry
    a_idx = np.repeat(np.arange(A.nnz), counts)
    start = np.repeat(np.cumsum(counts) - counts, counts)
    b_idx = np.repeat(B.indptr[rowA], counts) + (np.arange(counts.sum()) - start)
    return sp.csr_matrix((A.data[a_idx] * B.data[b_idx],
                          (rowA[a_idx], A.indices[a_idx] * nb + B.indices[b_idx])),
                         shape=(m, A.shape[1] * nb))


def discrand(m, p, rng=None):
    """DISCRAND  m draws (0-based indices) from the discrete distribution p."""
    rng = np.random.default_rng() if rng is None else rng
    cp = np.cumsum(np.asarray(p, float).ravel())
    u = rng.random(int(m))
    return np.minimum(np.searchsorted(cp, u, side='right'), cp.size - 1)


def markov(p):
    """MARKOV  Invariant distribution(s) of a Markov transition matrix.

    Returns q (n x numrec): column j is the invariant distribution of the
    j-th recurrent class (zero on states outside the class).
    """
    p = np.asarray(p.toarray() if sp.issparse(p) else p, dtype=float)
    n = p.shape[0]
    if p.shape[1] != n:
        raise ValueError('Transition matrix is not square')
    if np.any(p < 0):
        raise ValueError('Transition matrix contains negative elements')
    if np.any(np.abs(p.sum(axis=1) - 1) > 1e-12):
        raise ValueError('Rows of transition matrix do not sum to 1')
    # f[i,j] = 1 if j is accessible from i
    f = np.zeros((n, n))
    pos = (p != 0).astype(float)
    for j in range(n):
        r = pos[:, j].copy()
        while True:
            rnew = ((pos @ r + r) > 0).astype(float)
            if np.array_equal(rnew, r):
                break
            r = rnew
        f[:, j] = r
    ind = np.zeros((n, n))
    numrec = 0
    for i in range(n):
        if np.all(ind[i, :] == 0):
            j = f[i, :]
            if np.all(f[:, i] * j == j):            # all accessible states communicate
                members = np.flatnonzero(j)
                if members.size > 0:
                    ind[members, numrec] = 1
                    numrec += 1
    ind = ind[:, :numrec]
    q = np.zeros((n, numrec))
    for j in range(numrec):
        k = np.flatnonzero(ind[:, j])
        nk = k.size
        A = np.vstack([np.ones((1, nk)), np.eye(nk) - p[np.ix_(k, k)].T])
        rhs = np.r_[1.0, np.zeros(nk)]
        q[k, j] = np.linalg.lstsq(A, rhs, rcond=None)[0]
    return q


def minterp(scoord, x, s):
    """MINTERP  Multilinear interpolation of values x given on the grid scoord.

    scoord : vector (d=1) or list of d coordinate vectors
    x      : values at gridmake(scoord) (any shape with prod(n) rows when flattened in F order)
    s      : (m x d) evaluation points
    Extrapolates linearly outside the grid, like the MATLAB version.
    """
    if not isinstance(scoord, (list, tuple)):
        scoord = [scoord]
    scoord = [np.asarray(c, float).ravel() for c in scoord]
    N = int(np.prod([c.size for c in scoord]))
    x = np.asarray(x, float).reshape(N, -1, order='F')
    s = np.asarray(s, float).reshape(-1, len(scoord))
    B = None
    for i in reversed(range(len(scoord))):
        Bi = LinBasis(scoord[i]).bas(s[:, i])
        B = Bi if B is None else dprod(B, Bi)
    out = B @ x
    return out[:, 0] if out.shape[1] == 1 else out


def mnearest(scoord, x, s):
    """MNEAREST  Value of x at the grid point nearest to each row of s (used for discrete actions)."""
    if not isinstance(scoord, (list, tuple)):
        scoord = [scoord]
    scoord = [np.asarray(c, float).ravel() for c in scoord]
    N = int(np.prod([c.size for c in scoord]))
    x = np.asarray(x, float).reshape(N, -1, order='F')
    s = np.asarray(s, float).reshape(-1, len(scoord))
    full = np.zeros(s.shape[0], dtype=int)
    seg = 1
    for i, c in enumerate(scoord):
        ind = lookup(c, s[:, i], 3) - 1                    # 0-based left neighbour
        z = (s[:, i] - c[ind]) / (c[ind + 1] - c[ind])
        ind = ind + (z > 0.5)
        full += ind * seg
        seg *= c.size
    out = x[full]
    return out[:, 0] if out.shape[1] == 1 else out


# ==============================================================================================
# 2. Quadrature
# ==============================================================================================

def _qnw_tensor(rule1, n, *bounds):
    """Build a d-dimensional tensor rule from a 1-D rule(n_i, *bounds_i)."""
    n = np.atleast_1d(n).astype(int)
    d = n.size
    bnds = [np.broadcast_to(np.atleast_1d(np.asarray(b, float)), (d,)) for b in bounds]
    xs, ws = [], []
    for i in range(d):
        xi, wi = rule1(n[i], *[b[i] for b in bnds])
        xs.append(xi)
        ws.append(wi)
    if d == 1:
        return xs[0], ws[0]
    return gridmake(xs), ckron(ws[::-1]).ravel()


def _qnwlege1(n, a, b):
    z, w = np.polynomial.legendre.leggauss(int(n))
    return (a + b) / 2 + (b - a) / 2 * z, w * (b - a) / 2


def qnwlege(n, a=-1.0, b=1.0):
    """QNWLEGE  Gauss-Legendre nodes and weights on [a,b] (weights integrate, sum to b-a)."""
    return _qnw_tensor(_qnwlege1, n, a, b)


def qnwunif(n, a=0.0, b=1.0):
    """QNWUNIF  Nodes and probability weights for the uniform distribution on [a,b]."""
    x, w = qnwlege(n, a, b)
    return x, w / np.prod(np.asarray(b, float) - np.asarray(a, float))


def qnwnorm(n, mu=None, var=None):
    """QNWNORM  Gauss-Hermite nodes/weights for N(mu, var) (var is a variance or covariance matrix)."""
    n = np.atleast_1d(n).astype(int)
    d = n.size
    xs, ws = [], []
    for ni in n:
        z, w = np.polynomial.hermite.hermgauss(int(ni))
        xs.append(z * np.sqrt(2.0))
        ws.append(w / np.sqrt(np.pi))
    x = gridmake(xs)
    w = ckron(ws[::-1]).ravel()
    mu = np.zeros(d) if mu is None else np.atleast_1d(np.asarray(mu, float)).ravel()
    var = np.eye(d) if var is None else np.atleast_2d(np.asarray(var, float))
    R = np.linalg.cholesky(var).T                     # MATLAB chol: upper triangular, R'R = var
    x = x @ R + mu[None, :]
    return (x[:, 0] if d == 1 else x), w


def qnwlogn(n, mu=None, var=None):
    """QNWLOGN  Nodes/weights for the lognormal distribution: exp(N(mu, var))."""
    x, w = qnwnorm(n, mu, var)
    return np.exp(x), w


def _qnwcheb1(n, a, b):
    k = np.arange(n)
    x = (b + a) / 2 - (b - a) / 2 * np.cos(np.pi / n * (k + 0.5))
    j = np.arange(0, n, 2)
    coef = np.r_[1.0, -2.0 / (np.arange(1, n - 1, 2) * np.arange(3, n + 1, 2))]
    w = (b - a) / n * (np.cos(np.pi / n * np.outer(k + 0.5, j)) @ coef[:j.size])
    return x, w


def qnwcheb(n, a=-1.0, b=1.0):
    """QNWCHEB  Gauss-Chebyshev (Clenshaw-Curtis type) nodes and weights on [a,b]."""
    return _qnw_tensor(_qnwcheb1, n, a, b)


def _qnwtrap1(n, a, b):
    x = np.linspace(a, b, n)
    w = np.full(n, (b - a) / (n - 1))
    w[[0, -1]] *= 0.5
    return x, w


def qnwtrap(n, a=-1.0, b=1.0):
    """QNWTRAP  Trapezoid-rule nodes and weights."""
    return _qnw_tensor(_qnwtrap1, n, a, b)


def _qnwsimp1(n, a, b):
    if n % 2 == 0:
        warnings.warn('n must be an odd integer - increasing by 1')
        n += 1
    x = np.linspace(a, b, n)
    w = np.tile([2.0, 4.0], (n + 1) // 2)[:n]
    w[0] = w[-1] = 1.0
    return x, (b - a) / (n - 1) / 3 * w


def qnwsimp(n, a=-1.0, b=1.0):
    """QNWSIMP  Simpson-rule nodes and weights (n odd)."""
    return _qnw_tensor(_qnwsimp1, n, a, b)


def _qnwbeta1(n, a, b):
    z, w = roots_jacobi(int(n), b - 1.0, a - 1.0)    # weight (1-z)^(b-1) (1+z)^(a-1) on [-1,1]
    return (1 + z) / 2, w / w.sum()


def qnwbeta(n, a=1.0, b=1.0):
    """QNWBETA  Gaussian nodes/weights for the Beta(a,b) distribution on [0,1]."""
    return _qnw_tensor(_qnwbeta1, n, a, b)


def _qnwgamma1(n, a):
    z, w = roots_genlaguerre(int(n), a - 1.0)        # weight x^(a-1) exp(-x)
    return z, w / w.sum()


def qnwgamma(n, a=1.0):
    """QNWGAMMA  Gaussian nodes/weights for the Gamma(a) distribution (unit scale)."""
    return _qnw_tensor(_qnwgamma1, n, a)


def _primes(nmax):
    sieve = np.ones(nmax + 1, dtype=bool)
    sieve[:2] = False
    for i in range(2, int(nmax ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = False
    return np.flatnonzero(sieve)


def qnwequi(n, a, b, kind='N', rng=None):
    """QNWEQUI  Equidistributed sequences on [a,b]: 'N' Neiderreiter, 'W' Weyl, 'H' Haber, 'R' random."""
    a, b = np.atleast_1d(np.asarray(a, float)), np.atleast_1d(np.asarray(b, float))
    d = max(np.size(n), a.size, b.size)
    n = int(np.prod(n))
    i = np.arange(1, n + 1, dtype=float)[:, None]
    pp = np.sqrt(_primes(7920))
    kind = kind.upper()[0]
    if kind == 'N':
        x = i * 2.0 ** (np.arange(1, d + 1) / (d + 1))
    elif kind == 'W':
        x = i * pp[:d]
    elif kind == 'H':
        x = (i * (i + 1) / 2) * pp[:d]
    elif kind == 'R':
        x = (np.random.default_rng() if rng is None else rng).random((n, d))
    else:
        raise ValueError('Unknown sequence requested')
    if kind != 'R':
        x = x - np.fix(x)
    r = b - a
    x = a + x * r
    w = np.full(n, np.prod(r) / n)
    return (x[:, 0] if d == 1 else x), w


def quadrect(f, n, a, b, kind='lege', *args):
    """QUADRECT  Integrate f over the rectangle [a,b] with the chosen rule."""
    rules = {'lege': qnwlege, 'cheb': qnwcheb, 'trap': qnwtrap, 'simp': qnwsimp}
    if kind.lower() in rules:
        x, w = rules[kind.lower()](n, a, b)
    else:
        x, w = qnwequi(n, a, b, kind)
    return w @ f(x, *args)


# ==============================================================================================
# 3. Root-finding, complementarity and optimization
# ==============================================================================================

def _vec(x):
    return np.atleast_1d(np.asarray(x, dtype=float)).ravel().copy()


def bisect(f, a, b, *args, tol=1e-4):
    """BISECT  Root of a univariate (or element-wise vector) function on [a,b] by bisection."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    sa, sb = np.sign(f(a, *args)), np.sign(f(b, *args))
    if np.any(sa == sb):
        raise ValueError('In BISECT: root not bracketed')
    dx = 0.5 * (b - a)
    tol = dx * tol
    x = a + dx
    dx = sb * dx
    while np.any(np.abs(dx) > tol):
        dx = 0.5 * dx
        x = x - np.sign(f(x, *args)) * dx
    return x


def _linesearch(f, x, dx, fnorm, maxsteps, *args):
    """Backstepping line search shared by newton and broyden (MATLAB subfunction)."""
    fnormold = np.inf
    fvalold = None
    for it in range(1, maxsteps + 1):
        val = f(x + dx, *args)
        fvalnew = _vec(val[0] if isinstance(val, tuple) else val)
        fnormnew = np.linalg.norm(fvalnew, np.inf)
        if fnormnew < fnorm:
            return dx, fvalnew, fnormnew, 0, it
        if fnormold < fnormnew:
            return 2 * dx, fvalold, fnormold, 2, it
        fvalold, fnormold = fvalnew, fnormnew
        dx = dx / 2
    return dx, fvalnew, fnormnew, 1, maxsteps


def newton(f, x, *args, maxit=100, tol=np.sqrt(EPS), maxsteps=25, showiters=False):
    """NEWTON  Root of f via Newton's method with backstepping. f(x) returns (fval, fjac)."""
    x = _vec(x)
    maxsteps = max(maxsteps, 1)
    for it in range(1, maxit + 1):
        fval, fjac = f(x, *args)
        fval = _vec(fval)
        fnorm = np.linalg.norm(fval, np.inf)
        if fnorm < tol:
            return x
        dx = -np.linalg.solve(np.atleast_2d(fjac), fval)
        if np.any(~np.isfinite(dx)):
            warnings.warn('Infinities or NaNs encountered.')
            return x
        dx, _, fnormnew, _, backstep = _linesearch(f, x, dx, fnorm, maxsteps, *args)
        x = x + dx
        if showiters:
            print('%4i %4i %6.2e' % (it, backstep, fnormnew))
    warnings.warn('Failure to converge in newton')
    return x


def fdjac(f, x, *args, tol=EPS ** (1 / 3)):
    """FDJAC  Two-sided finite-difference Jacobian of f at x."""
    x = _vec(x)
    h = tol * np.maximum(np.abs(x), 1)
    xh1, xh0 = x + h, x - h
    h = xh1 - xh0
    cols = []
    for j in range(x.size):
        xx = x.copy(); xx[j] = xh1[j]; f1 = _vec(f(xx, *args))
        xx[j] = xh0[j]; f0 = _vec(f(xx, *args))
        cols.append((f1 - f0) / h[j])
    return np.column_stack(cols)


def fdhess(f, x, *args, tol=EPS ** (1 / 4)):
    """FDHESS  Finite-difference Hessian of a scalar function f at x."""
    x = _vec(x)
    k = x.size
    fx = float(f(x, *args))
    h = tol * np.maximum(np.abs(x), 1)
    h = (x + h) - x
    ee = np.diag(h)
    gplus = np.array([float(f(x + ee[:, i], *args)) for i in range(k)])
    gminus = np.array([float(f(x - ee[:, i], *args)) for i in range(k)])
    H = np.outer(h, h)
    for i in range(k):
        for j in range(k):
            if i == j:
                H[i, j] = (gplus[i] + gminus[j] - 2 * fx) / H[i, j]
            else:
                fxx = float(f(x + ee[:, i] - ee[:, j], *args))
                H[i, j] = (gplus[i] + gminus[j] - fx - fxx) / H[i, j]
    return (H + H.T) / 2


def broyden(f, x, *args, maxit=100, tol=np.sqrt(EPS), maxsteps=25, showiters=False,
            initb=None, initi=False, restarts=True):
    """BROYDEN  Root of f via Broyden's inverse update with backstepping. f(x) returns fval."""
    x = _vec(x)
    maxsteps = max(maxsteps, 1)
    fun = lambda z, *a: _vec(f(z, *a))

    def init_jac(z):
        if initi:
            return np.eye(z.size)
        return np.linalg.inv(fdjac(fun, z, *args))

    fjacinv = init_jac(x) if initb is None else np.array(initb, float)
    fval = fun(x, *args)
    fnorm = np.linalg.norm(fval, np.inf)
    for it in range(1, maxit + 1):
        if fnorm < tol:
            return x
        dx = -(fjacinv @ fval)
        if np.any(~np.isfinite(dx)):
            warnings.warn('Infinities or NaNs encountered in broyden')
            return x
        dx, fvalnew, fnormnew, lineflag, backstep = _linesearch(fun, x, dx, fnorm, maxsteps, *args)
        x = x + dx
        if lineflag > 0 and restarts:
            fjacinv = init_jac(x)
        else:
            temp = fjacinv @ (fvalnew - fval)
            fjacinv = fjacinv + np.outer(dx - temp, dx @ fjacinv) / (dx @ temp)
        fval, fnorm = fvalnew, fnormnew
        if showiters:
            print('%4i %4i %6.2e' % (it, backstep, fnorm))
    warnings.warn('Failure to converge in broyden')
    return x


def fixpoint(g, x, *args, maxit=100, tol=np.sqrt(EPS)):
    """FIXPOINT  Fixed point x = g(x) by function iteration."""
    x = np.asarray(x, float)
    for it in range(maxit):
        gval = np.asarray(g(x, *args), float)
        if np.linalg.norm(np.ravel(gval - x)) < tol:
            return x
        x = gval
    warnings.warn('Failure to converge in fixpoint')
    return x


def minmax(x, a, b, fval, fjac=None):
    """MINMAX  min(max(f, a-x), b-x) reformulation of the NCP/MCP (and its Jacobian)."""
    x = _vec(x)
    a = np.broadcast_to(np.asarray(a, float), x.shape)
    b = np.broadcast_to(np.asarray(b, float), x.shape)
    da, db = a - x, b - x
    fhat = np.minimum(np.maximum(fval, da), db)
    if fjac is None:
        return fhat
    J = -np.eye(x.size)
    i = (fval > da) & (fval < db)
    J[i, :] = np.asarray(fjac)[i, :]
    return fhat, J


def smooth(x, a, b, fx, J=None):
    """SMOOTH  Semismooth (Fischer-Burmeister) reformulation of the MCP (and its Jacobian)."""
    x = _vec(x)
    a = np.broadcast_to(np.asarray(a, float), x.shape)
    b = np.broadcast_to(np.asarray(b, float), x.shape)
    dainf, dbinf = np.isneginf(a), np.isposinf(b)
    with np.errstate(invalid='ignore'):
        da, db = a - x, b - x
        sq1 = np.sqrt(fx ** 2 + da ** 2)
        pval = np.where(dainf, fx, fx + sq1 + da)
        sq2 = np.sqrt(pval ** 2 + db ** 2)
        fxnew = np.where(dbinf, pval, pval - sq2 + db)
        if J is None:
            return fxnew
        dpdy = np.where(dainf, 1.0, 1 + fx / sq1)
        dpdz = np.where(dainf, 0.0, 1 + da / sq1)
        dmdy = np.where(dbinf, 1.0, 1 - pval / sq2)
        dmdz = np.where(dbinf, 0.0, 1 - db / sq2)
    ff = dmdy * dpdy
    xx = dmdy * dpdz + dmdz
    return fxnew, ff[:, None] * np.asarray(J) - np.diag(xx)


def ncpsolve(f, a, b, x=None, *args, maxit=100, tol=np.sqrt(EPS), maxsteps=10, kind='smooth', showiters=False):
    """NCPSOLVE  Solve the complementarity problem a <= x <= b  _|_  f(x). f returns (fval, fjac).

    Returns (x, fval).
    """
    reform = smooth if kind == 'smooth' else minmax
    a, b = _vec(a), _vec(b)
    x = np.zeros_like(a) if x is None else _vec(x)
    for it in range(1, maxit + 1):
        fval, fjac = f(x, *args)
        ftmp, J = reform(x, a, b, _vec(fval), np.atleast_2d(fjac))
        fnorm = np.linalg.norm(ftmp, np.inf)
        if fnorm < tol:
            return x, _vec(fval)
        dx = -np.linalg.solve(J, ftmp)
        fnormold = np.inf
        for backstep in range(1, maxsteps + 1):
            xnew = x + dx
            fnew = reform(xnew, a, b, _vec(f(xnew, *args)[0]))
            fnormnew = np.linalg.norm(fnew, np.inf)
            if fnormnew < fnorm:
                break
            if fnormold < fnormnew:
                dx = 2 * dx
                break
            fnormold = fnormnew
            dx = dx / 2
        x = x + dx
        if showiters:
            print('%4i %4i %6.2e' % (it, backstep, fnormnew))
    warnings.warn('Failure to converge in ncpsolve')
    return x, _vec(f(x, *args)[0])


def lcpsolve(M, q, a, b, x=None, maxit=100, tol=np.sqrt(EPS), maxsteps=20, kind='smooth'):
    """LCPSOLVE  Linear complementarity problem a <= x <= b _|_ Mx + q, via safeguarded Newton. Returns (x, z)."""
    reform = smooth if kind == 'smooth' else minmax
    M, q = np.asarray(M, float), _vec(q)
    x = q.copy() if x is None else _vec(x)
    for it in range(maxit):
        z = M @ x + q
        ztmp, Mtil = reform(x, a, b, z, M)
        fnorm = np.linalg.norm(ztmp)
        if fnorm < tol:
            return x, z
        dx = -np.linalg.solve(Mtil, ztmp)
        fnormold = np.inf
        for backstep in range(maxsteps):
            xnew = x + dx
            ztmp = reform(xnew, a, b, M @ xnew + q)
            fnormnew = np.linalg.norm(ztmp)
            if fnormnew < fnorm:
                break
            if fnormold < fnormnew:
                dx = 2 * dx
                break
            fnormold = fnormnew
            dx = dx / 2
        x = x + dx
    warnings.warn('Failure to converge in lcpsolve')
    return x, M @ x + q


def golden(f, a, b, *args, tol=np.sqrt(EPS)):
    """GOLDEN  Local maximum of a univariate function on [a,b] by golden-section search. Returns (x, f(x))."""
    alpha1 = (3 - np.sqrt(5)) / 2
    alpha2 = (np.sqrt(5) - 1) / 2
    a, b = np.asarray(a, float), np.asarray(b, float)
    d = b - a
    x1, x2 = a + alpha1 * d, a + alpha2 * d
    f1, f2 = f(x1, *args), f(x2, *args)
    d = alpha1 * alpha2 * d
    while np.max(d) > tol:
        d = d * alpha2
        i = f2 < f1                       # True: x2 is the new upper bound; False: x1 the new lower bound
        x1, x2 = np.where(i, x1 - d, x2), np.where(i, x1, x2 + d)
        f1, f2 = f(x1, *args), f(x2, *args)   # works element-wise for vectors of problems
    i = f2 > f1
    x = np.where(i, x2, x1)
    fx = np.where(i, f2, f1)
    return (float(x), float(fx)) if np.ndim(x) == 0 else (x, fx)


def neldmead(f, x, S=None, *args, maxit=500, tol=np.sqrt(EPS), showiters=False):
    """NELDMEAD  Maximize f via the Nelder-Mead simplex algorithm. Returns (x, S)."""
    x = _vec(x)
    n = x.size
    n1 = n + 1
    if S is None:
        S = np.column_stack([x] + [x + np.eye(n)[:, i] * (0.05 * x[i] + 0.00025 * (abs(x[i]) < EPS))
                                   for i in range(n)])
    S = np.array(S, float)
    fS = np.array([float(f(S[:, i], *args)) for i in range(n1)])
    ind = np.argsort(fS, kind='stable')
    rfactor = 1 + 2 / n
    tol0 = np.sqrt(EPS)
    it = 0
    for it in range(1, maxit + 1):
        besti, worsti2, worsti = ind[-1], ind[1], ind[0]
        if ((fS[besti] - fS[worsti]) / (abs(fS[worsti]) + abs(fS[besti]) + tol0) < tol and
                np.max(np.max(np.abs(S[:, [besti]] - S), axis=1) / (np.abs(S[:, besti]) + tol0)) <= tol):
            break
        xworst = S[:, worsti].copy()
        xtest = (2 / n) * S.sum(axis=1) - rfactor * xworst          # reflection
        fxtest = float(f(xtest, *args))
        if fxtest > fS[worsti2]:
            if fxtest > fS[besti]:                                  # try expansion
                xtest2 = 1.5 * xtest - 0.5 * xworst
                fxtest2 = float(f(xtest2, *args))
                if fxtest2 > fxtest:
                    xtest, fxtest = xtest2, fxtest2
            S[:, worsti], fS[worsti] = xtest, fxtest
        else:
            xtest = 0.75 * xworst + 0.25 * xtest                    # contraction
            fxtest = float(f(xtest, *args))
            if fxtest > fS[worsti2]:
                S[:, worsti], fS[worsti] = xtest, fxtest
            else:                                                   # shrink toward best
                S = (S + S[:, [besti]]) / 2
                for i in range(n1):
                    if i != besti:
                        fS[i] = float(f(S[:, i], *args))
        ind = np.argsort(fS, kind='stable')
        if showiters:
            print('%4i %6.2e %6.2e' % (it, fS[ind[0]], fS[ind[-1]]))
    ind = ind[::-1]
    S = S[:, ind]
    if it >= maxit:
        warnings.warn('Maximum iterations exceeded in Nelder-Mead')
    return S[:, 0], S


def qnewton(f, x, A=None, *args, maxit=250, tol=np.sqrt(EPS), eps0=1.0, eps1=1e-12, method='bfgs', showiters=False):
    """QNEWTON  Maximize f via quasi-Newton (BFGS by default, 'dfp' or 'steepest').

    f(x) returns (fval, gradient). A is the initial inverse-Hessian approximation.
    The step length uses backtracking with an Armijo test (simplification of OPTSTEP).
    Returns (x, A).
    """
    x = _vec(x)
    k = x.size
    fx0, g0 = f(x, *args)
    g0 = _vec(g0)
    if np.all(np.abs(g0) < EPS):
        return x, A
    reset = A is None
    if A is None:
        A = -np.eye(k) / max(abs(fx0), 1)

    def step(x, fx0, g0, d):
        s = 1.0
        for _ in range(50):
            fx, _ = f(x + s * d, *args)
            if fx >= fx0 + 1e-4 * s * (d @ g0):
                return s, fx
            s /= 2
        return s, fx

    for it in range(1, maxit + 1):
        d = -(A @ g0)
        if (d @ g0) / (d @ d) < eps1:                      # must go uphill
            A = -np.eye(k) / max(abs(fx0), 1)
            d = g0 / max(abs(fx0), 1)
            reset = True
        s, fx = step(x, fx0, g0, d)
        if fx <= fx0:
            if reset:
                warnings.warn('Iterations stuck in qnewton')
                return x, A
            A = -np.eye(k) / max(abs(fx0), 1)
            d = g0 / max(abs(fx0), 1)
            s, fx = step(x, fx0, g0, d)
        d = s * d
        x = x + d
        fx, g = f(x, *args)
        g = _vec(g)
        if showiters:
            print('qnewton: %4i %16.4f %16.4f %16.4f' % (it, fx, np.linalg.norm(d), np.linalg.norm(g)))
        if (((fx - fx0) / (abs(fx) + eps0) < tol and np.all(np.abs(d) / (np.abs(x) + eps0) < tol))
                or np.all(np.abs(g) < EPS)):
            return x, A
        u = g - g0
        ud = u @ d
        if method == 'steepest' or abs(ud) < EPS:
            A = -np.eye(k) / max(abs(fx), 1)
            reset = True
        elif method == 'dfp':
            v = A @ u
            A = A + np.outer(d, d) / ud - np.outer(v, v) / (u @ v)
            reset = False
        else:                                              # BFGS
            w = d - A @ u
            wd = np.outer(w, d)
            A = A + ((wd + wd.T) - (u @ w) * np.outer(d, d) / ud) / ud
            reset = False
        fx0, g0 = fx, g
    warnings.warn('Maximum iterations exceeded in qnewton')
    return x, A


# ==============================================================================================
# 4. Function approximation
# ==============================================================================================

class ChebBasis:
    """Chebyshev polynomial family on [a,b] (CHEBDEF/CHEBNODE/CHEBBAS)."""
    bastype = 'cheb'

    def __init__(self, n, a, b):
        if n <= 0 or int(n) != n:
            raise ValueError('n must be a positive integer')
        if a >= b:
            raise ValueError('Left end-point (a) must be less than right end-point (b)')
        self.n, self.a, self.b = int(n), float(a), float(b)
        self.parms = (self.n, self.a, self.b)

    def nodes(self):
        k = np.pi * (np.arange(self.n) + 0.5)
        return (self.a + self.b) / 2 - np.cos(k / self.n) * (self.b - self.a) / 2

    def bas(self, x, order=0):
        x = np.asarray(x, float).ravel()
        n, a, b = self.n, self.a, self.b
        z = (2 * x - (a + b)) / (b - a)
        C = np.polynomial.chebyshev
        if order == 0:
            return C.chebvander(z, n - 1)
        if order > 0:
            if order >= n:
                return np.zeros((x.size, n))
            D = C.chebder(np.eye(n), m=order, scl=2.0 / (b - a), axis=0)           # (n-order) x n
            return C.chebvander(z, n - 1 - order) @ D
        I = C.chebint(np.eye(n), m=-order, lbnd=-1, scl=(b - a) / 2.0, axis=0)      # (n-order) x n
        return C.chebvander(z, n - 1 - order) @ I


def _splidop(breaks, k, order):
    """SPLIDOP  Derivative (order>0) or integral (order<0) operator for B-spline coefficients."""
    n = breaks.size + k - 1
    kk = max(k - 1, k - order - 1)
    aug = np.r_[np.full(kk, breaks[0]), breaks, np.full(kk, breaks[-1])]
    D = None
    if order > 0:
        for i in range(1, order + 1):
            temp = (k + 1 - i) / (aug[k:n + k - i] - aug[i - 1:n - 1])
            Di = sp.diags([-temp, temp], [0, 1], shape=(n - i, n + 1 - i), format='csr')
            D = Di if D is None else Di @ D
    elif order < 0:
        temp = (aug[kk + 1:kk + n + 1] - aug[kk - k:kk + n - k]) / (k + 1)
        D = sp.csr_matrix(np.tril(np.ones((n + 1, 1)) * temp[None, :], -1))
        for i in range(-2, order - 1, -1):
            temp = (aug[kk + 1:kk + n - i] - aug[kk - k + i + 1:kk + n - k]) / (k - i)
            D = sp.csr_matrix(np.tril(np.ones((n - i, 1)) * temp[None, :], -1)) @ D
    return D


class SpliBasis:
    """Polynomial spline family of order k (SPLIDEF/SPLINODE/SPLIBAS); k=3 is cubic."""
    bastype = 'spli'

    def __init__(self, breaks, evennum=0, k=3):
        breaks = np.asarray(breaks, float).ravel()
        k = 3 if k is None else int(k)
        evennum = 0 if evennum is None else int(evennum)
        if breaks.size < 2:
            raise ValueError('breakpoint sequence must contain at least two elements')
        if evennum == 0:
            if breaks.size == 2:
                evennum = 2
        else:
            if breaks.size == 2:
                breaks = np.linspace(breaks[0], breaks[1], evennum)
            else:
                raise ValueError('Breakpoint sequence must contain 2 values when evennum>0')
        self.breaks, self.evennum, self.k = breaks, evennum, k
        self.n = breaks.size + k - 1
        self.a, self.b = breaks[0], breaks[-1]
        self.parms = (breaks, evennum, k)

    def nodes(self):
        a, b, k, n = self.a, self.b, self.k, self.n
        x = np.cumsum(np.r_[np.full(k, a), self.breaks, np.full(k, b)])
        x = (x[k:n + k] - x[:n]) / k
        x[0], x[-1] = a, b
        return x

    def bas(self, x, order=0):
        x = np.asarray(x, float).ravel()
        breaks, k, n, a, b = self.breaks, self.k, self.n, self.a, self.b
        if order >= k:
            raise ValueError('Order of differentiation must be less than k')
        m = x.size
        kk = k - order                                   # degree of the basis actually evaluated
        aug = np.r_[np.full(kk, a), breaks, np.full(kk, b)]
        ind = lookup(aug, x, 3)                          # 1-based, as in MATLAB
        bas = np.zeros((m, kk + 1))
        bas[:, 0] = 1.0
        for j in range(1, kk + 1):                       # Cox-de Boor recursion
            for jj in range(j, 0, -1):
                b0 = aug[ind + jj - j - 1]
                b1 = aug[ind + jj - 1]
                temp = bas[:, jj - 1] / (b1 - b0)
                bas[:, jj] = (x - b0) * temp + bas[:, jj]
                bas[:, jj - 1] = (b1 - x) * temp
        cols = ind[:, None] + np.arange(order - k, 1)[None, :] - 1
        rows = np.repeat(np.arange(m)[:, None], kk + 1, axis=1)
        B = sp.csr_matrix((bas.ravel(), (rows.ravel(), cols.ravel())), shape=(m, n - order))
        if order != 0:
            B = B @ _splidop(breaks, k, order)
        B = sp.csr_matrix(B)
        B.eliminate_zeros()          # like MATLAB's sparse(): no stored zeros, so 0*(-inf) never occurs
        return B


class LinBasis:
    """Piecewise-linear family on given breakpoints (LINDEF/LINNODE/LINBAS)."""
    bastype = 'lin'

    def __init__(self, breaks, evennum=0):
        breaks = np.asarray(breaks, float).ravel()
        evennum = 0 if evennum is None else int(evennum)
        if breaks.size < 2:
            raise ValueError('breakpoint sequence must contain at least two elements')
        if evennum != 0:
            if breaks.size == 2:
                breaks = np.linspace(breaks[0], breaks[1], evennum)
            elif np.any(np.abs(np.diff(np.diff(breaks))) > 5e-15 * np.mean(np.abs(breaks))):
                raise ValueError('breakpoint sequence is not evenly spaced')
            evennum = breaks.size
        if np.any(np.diff(breaks) <= 0):
            raise ValueError('breakpoint sequence must be increasing')
        self.breaks, self.evennum = breaks, evennum
        self.n, self.a, self.b = breaks.size, breaks[0], breaks[-1]
        self.parms = (breaks, evennum)

    def nodes(self):
        return self.breaks.copy()

    def bas(self, x, order=0):
        x = np.asarray(x, float).ravel()
        m, n, br = x.size, self.n, self.breaks
        if order > 0:                                    # LINDOP: differences on successive midpoints
            newbreaks, D = br.copy(), None
            for _ in range(order):
                if newbreaks.size < 2:
                    return sp.csr_matrix((m, n))
                dd = 1.0 / np.diff(newbreaks)
                nn = newbreaks.size
                Di = sp.csr_matrix((np.r_[-dd, dd], (np.r_[np.arange(nn - 1), np.arange(nn - 1)],
                                                      np.r_[np.arange(nn - 1), np.arange(1, nn)])),
                                   shape=(nn - 1, nn))
                D = Di if D is None else Di @ D
                newbreaks = (newbreaks[:-1] + newbreaks[1:]) / 2
            Bn = sp.csr_matrix(np.ones((m, 1))) if newbreaks.size == 1 else LinBasis(newbreaks).bas(x)
            return sp.csr_matrix(Bn @ D)
        if order < 0:
            raise NotImplementedError('integrals of piecewise-linear bases are not ported')
        if self.evennum:
            ind = np.fix((x - br[0]) * ((n - 1) / (br[-1] - br[0]))).astype(int) + 1
            ind = np.minimum(np.maximum(ind, 1), n - 1)
        else:
            ind = lookup(br, x, 3)
        z = (x - br[ind - 1]) / (br[ind] - br[ind - 1])
        rows = np.r_[np.arange(m), np.arange(m)]
        cols = np.r_[ind - 1, ind]
        B = sp.csr_matrix((np.r_[1 - z, z], (rows, cols)), shape=(m, n))
        B.eliminate_zeros()          # like MATLAB's sparse(): no stored zeros, so 0*(-inf) never occurs
        return B


class FunSpace:
    """Function family definition structure (the MATLAB fspace struct)."""

    def __init__(self, bases):
        self.bases = list(bases)
        self.d = len(self.bases)
        self.n = np.array([B.n for B in self.bases], dtype=int)
        self.a = np.array([B.a for B in self.bases], dtype=float)
        self.b = np.array([B.b for B in self.bases], dtype=float)
        self.bastype = [B.bastype for B in self.bases]
        self.parms = [B.parms for B in self.bases]
        self.N = int(np.prod(self.n))

    def __repr__(self):
        return 'FunSpace(d=%d, n=%s, bastype=%s, a=%s, b=%s)' % (self.d, list(self.n), self.bastype,
                                                               list(self.a), list(self.b))


def fundef(*specs):
    """FUNDEF  fspace from specs ('cheb',n,a,b), ('spli',breaks,evennum,k), ('lin',breaks,evennum)."""
    make = {'cheb': ChebBasis, 'spli': SpliBasis, 'lin': LinBasis}
    return FunSpace([make[s[0]](*s[1:]) for s in specs])


def fundefn(bastype, n, a, b, order=None, *discrete):
    """FUNDEFN  fspace of a given type on [a,b] (vectors for d>1), plus optional discrete dimensions."""
    specs = []
    if bastype:
        n, a, b = np.atleast_1d(n), np.atleast_1d(a), np.atleast_1d(b)
        if not (n.size == a.size == b.size):
            raise ValueError('a and b must be same dimension as n')
        if np.any(n < 2):
            raise ValueError('n(i) must be greater than one')
        order = 3 if order is None else order
        for i in range(n.size):
            if bastype == 'cheb':
                specs.append(('cheb', int(n[i]), a[i], b[i]))
            elif bastype == 'spli':
                specs.append(('spli', [a[i], b[i]], int(n[i]) - order + 1, order))
            elif bastype == 'lin':
                specs.append(('lin', [a[i], b[i]], int(n[i])))
            else:
                raise ValueError("basis type must be 'cheb','spli', or 'lin'")
    for v in discrete:
        v = np.asarray(v, float).ravel()
        even = np.all(np.abs(np.diff(np.diff(v))) < 5e-15 * np.mean(np.abs(v)))
        specs.append(('lin', v, v.size if even else 0))
    return fundef(*specs)


def funnode(fspace):
    """FUNNODE  Standard nodes: a vector if d=1, else a list of d coordinate vectors."""
    x = [B.nodes() for B in fspace.bases]
    return x[0] if fspace.d == 1 else x


def _is_grid(fspace, x):
    return isinstance(x, (list, tuple)) and fspace.d > 1


def _points(fspace, x):
    """Evaluation points as an (m x d) array."""
    if _is_grid(fspace, x):
        return gridmake(x)
    if isinstance(x, (list, tuple)) and fspace.d == 1 and len(x) == 1:
        x = x[0]
    x = np.asarray(x, float)
    if fspace.d == 1:
        return x.reshape(-1, 1)
    return x.reshape(-1, fspace.d)


def _order_rows(fspace, order):
    """Normalize ORDER to a (k x d) integer array; flag whether a single order was requested."""
    d = fspace.d
    if order is None:
        return np.zeros((1, d), dtype=int), True
    o = np.asarray(order, dtype=int)
    if o.ndim == 0:
        return np.full((1, d), int(o)), True
    if d == 1:
        return o.reshape(-1, 1), False
    if o.ndim == 1:
        return o.reshape(1, d), True
    return o, False


def _combine(mats, grid):
    """Tensor (grid) or row-wise (points) product of per-dimension bases, last dimension slowest."""
    B = mats[-1]
    for M in mats[-2::-1]:
        if grid:
            B = sp.kron(B, M, format='csr') if (sp.issparse(B) or sp.issparse(M)) else np.kron(B, M)
        else:
            B = dprod(B, M)
    return B


class _BasisCache:
    """Per-dimension basis matrices for one set of evaluation points, reused across orders."""

    def __init__(self, fspace, x=None):
        self.fspace = fspace
        x = funnode(fspace) if x is None else x
        self.grid = _is_grid(fspace, x)
        if self.grid:
            self.coords = [np.asarray(c, float).ravel() for c in x]
        else:
            X = _points(fspace, x)
            self.coords = [X[:, i] for i in range(fspace.d)]
        self.m = int(np.prod([c.size for c in self.coords])) if self.grid else self.coords[0].size
        self._store = {}

    def dim(self, i, o):
        key = (i, int(o))
        if key not in self._store:
            self._store[key] = self.fspace.bases[i].bas(self.coords[i], int(o))
        return self._store[key]

    def matrix(self, orow):
        return _combine([self.dim(i, orow[i]) for i in range(self.fspace.d)], self.grid)


def funbas(fspace, x=None, order=None):
    """FUNBAS  Basis matrix (m x prod(n)) at points x (matrix) or grid x (list), for one derivative order."""
    rows, _ = _order_rows(fspace, order)
    return _BasisCache(fspace, x).matrix(rows[0])


def funeval(c, fspace, x=None, order=None):
    """FUNEVAL  Evaluate the approximant with coefficients c (or derivatives/integrals) at x.

    x     : points (m x d array; a vector when d=1) or a list of d grid vectors.
    order : scalar, length-d vector, or (k x d) array of orders.
            For d=1 a list such as [0, 1, 2] requests several orders.
    Returns an (m,) array for vector c and a single order; (m, p) for matrix c;
    an extra trailing axis of length k when several orders are requested.
    Grid results are stacked in gridmake order (reshape with order='F').
    """
    c = np.asarray(c, float)
    rows, single = _order_rows(fspace, order)
    cache = _BasisCache(fspace, x)
    out = [np.asarray(cache.matrix(r) @ c) for r in rows]
    return out[0] if single else np.stack(out, axis=-1)


def _fit_solve(B, y):
    """B \\ y: exact solve for square systems, least squares otherwise."""
    if sp.issparse(B):
        if B.shape[0] == B.shape[1]:
            return spla.spsolve(sp.csc_matrix(B), y).reshape(B.shape[1], -1)
        B = B.toarray()
    if B.shape[0] == B.shape[1]:
        return np.linalg.solve(B, y)
    return np.linalg.lstsq(B, y, rcond=None)[0]


def funfitxy(fspace, x, y):
    """FUNFITXY  Coefficients that interpolate (or least-squares fit) y = f(x)."""
    y = np.asarray(y, float)
    vec = y.ndim == 1
    Y = y.reshape(y.shape[0], -1)
    if fspace.N > Y.shape[0]:
        raise ValueError('Insufficient number of data points')
    if x is None or _is_grid(fspace, x):
        cache = _BasisCache(fspace, x)
        mats = [cache.dim(i, 0) for i in range(fspace.d)]
        m = [M.shape[0] for M in mats]
        T = Y.reshape(m + [Y.shape[1]], order='F')
        for i, M in enumerate(mats):                     # CKRONXI: solve dimension by dimension
            M = M.toarray() if sp.issparse(M) else M
            T = np.moveaxis(T, i, 0)
            sh = T.shape
            Z = _fit_solve(M, T.reshape(sh[0], -1))
            T = np.moveaxis(Z.reshape((M.shape[1],) + sh[1:]), 0, i)
        C = T.reshape(-1, Y.shape[1], order='F')
    else:
        C = _fit_solve(funbas(fspace, x), Y)
    return C[:, 0] if vec else C


def funfitf(fspace, f, *args):
    """FUNFITF  Interpolate a function f at the standard nodes. f receives (N x d) points (a vector if d=1)."""
    x = funnode(fspace)
    y = f(x, *args) if fspace.d == 1 else f(gridmake(x), *args)
    return funfitxy(fspace, x, y)


def fund(c, fspace, x, nderiv=2):
    """FUND  Values, gradients (m x d) and Hessians (m x d x d) of a scalar approximant at points x."""
    c = np.asarray(c, float).ravel()
    cache = _BasisCache(fspace, _points(fspace, x))
    d, m = fspace.d, cache.m
    F = np.asarray(cache.matrix(np.zeros(d, int)) @ c)
    if nderiv < 1:
        return F
    E = np.eye(d, dtype=int)
    J = np.column_stack([cache.matrix(E[i]) @ c for i in range(d)])
    if nderiv < 2:
        return F, J
    H = np.zeros((m, d, d))
    for i in range(d):
        for j in range(i, d):
            H[:, i, j] = H[:, j, i] = cache.matrix(E[i] + E[j]) @ c
    return F, J, H


# ==============================================================================================
# 5. Discrete-state, discrete-action dynamic programming
# ==============================================================================================

def _ddp_transitions(model, n, m):
    if 'transfunc' in model:
        g = np.asarray(model['transfunc'], dtype=int)
        return sp.csr_matrix((np.ones(n * m), (np.arange(n * m), g.ravel(order='F'))), shape=(n * m, n))
    P = np.asarray(model['transprob'], dtype=float)
    if P.shape == (m, n, n):
        P = P.reshape(m * n, n)                     # row index = action*n + state
    elif P.shape != (n * m, n):
        raise ValueError('P has the wrong size')
    return sp.csr_matrix(P)


def ddpsolve(model, v=None, algorithm='newton', maxit=100, tol=np.sqrt(EPS), prtiters=True):
    """DDPSOLVE  Solve a discrete-state/action dynamic program. Returns (v, x, pstar)."""
    f = np.asarray(model['reward'], dtype=float)
    n, m = f.shape
    T = model.get('horizon', model.get('T', np.inf))
    P = _ddp_transitions(model, n, m)
    delta = np.asarray(model['discount'], dtype=float)
    delta = np.full(n * m, float(delta)) if delta.size == 1 else delta.ravel()
    fF = f.ravel(order='F')

    def valmax(v):
        Q = f + (delta * (P @ v)).reshape(m, n).T
        x = Q.argmax(axis=1)
        return Q[np.arange(n), x], x

    def valpol(x):
        ind = n * x + np.arange(n)
        return P[ind, :], fF[ind], ind

    if T < np.inf:
        if prtiters:
            print('Solve Bellman equation via backward recursion')
        T = int(T)
        vterm = np.asarray(model.get('vterm', np.zeros(n)), dtype=float).ravel()
        if vterm.size != n:
            raise ValueError('model.vterm has improper size')
        V = np.zeros((n, T + 1)); V[:, T] = vterm
        X = np.zeros((n, T), dtype=int)
        pstar = np.zeros((n, n, T))
        for t in range(T - 1, -1, -1):
            V[:, t], X[:, t] = valmax(V[:, t + 1])
            pstar[:, :, t] = valpol(X[:, t])[0].toarray()
        return V, X, pstar

    v = np.zeros(n) if v is None else np.asarray(v, float).ravel()
    change = np.inf
    if algorithm == 'newton':
        if prtiters:
            print('Solve Bellman equation via Newton method (policy iteration)')
        x = -np.ones(n, dtype=int)                   # impossible policy, so iteration 1 never stops early
        I = sp.identity(n, format='csc')
        for it in range(1, maxit + 1):
            vold, xold = v, x
            v, x = valmax(v)
            pstar, fstar, ind = valpol(x)
            v = spla.spsolve(sp.csc_matrix(I - sp.diags(delta[ind]) @ pstar), fstar)
            change = np.linalg.norm(v - vold)
            if prtiters:
                print('%5i %10.1e' % (it, change))
            if np.array_equal(x, xold):
                break
    elif algorithm == 'funcit':
        if prtiters:
            print('Solve Bellman equation via function iteration')
        for it in range(1, maxit + 1):
            vold = v
            v, x = valmax(v)
            change = np.linalg.norm(v - vold)
            if prtiters:
                print('%5i %10.1e' % (it, change))
            if change < tol:
                break
        pstar = valpol(x)[0]
    else:
        raise ValueError('algorithm must be newton or funcit')
    if change > tol:
        warnings.warn('Failure to converge in ddpsolve')
    return v, x, pstar.toarray()


def ddpsimul(pstar, s, N, x=None, rng=None):
    """DDPSIMUL  Simulate the controlled Markov chain. s holds initial state indices (0-based).

    Returns spath (k x N+1), and xpath if x (the policy, n or n x T) is given.
    """
    rng = np.random.default_rng() if rng is None else rng
    pstar = np.asarray(pstar.toarray() if sp.issparse(pstar) else pstar, float)
    s = np.atleast_1d(np.asarray(s, dtype=int)).copy()
    k, n = s.size, pstar.shape[1]
    if pstar.ndim == 3:
        T = pstar.shape[2]
        if N > T:
            warnings.warn('Request for simulations beyond the problem time horizon are ignored')
        N = min(N, T)
    spath = np.zeros((k, N + 1), dtype=int)
    for t in range(N + 1):
        spath[:, t] = s
        if t < N:
            cp = np.cumsum(pstar if pstar.ndim == 2 else pstar[:, :, t], axis=1)
            r = rng.random(k)
            s = np.minimum((r[:, None] > cp[s, :]).sum(axis=1), n - 1)
    if x is None:
        return spath
    x = np.asarray(x)
    if x.ndim == 1:
        xpath = x[spath]
    else:
        xpath = np.column_stack([x[spath[:, t], min(t, x.shape[1] - 1)] for t in range(N + 1)])
    return spath, xpath


# ==============================================================================================
# 6. Continuous-state dynamic programming
# ==============================================================================================

def _call(func, flag, s, x, e, params):
    out = func(flag, s, x, e, *params)
    return out if isinstance(out, tuple) else (out,)


def _shocks(model):
    e = _as2d(model['e']) if 'e' in model else np.zeros((1, 1))
    w = np.asarray(model.get('w', [1.0]), float).ravel()
    return e, w


def _rows(e, k, ns):
    return np.repeat(e[k:k + 1, :], ns, axis=0)


def _valfunc(c, fspace, s, x, e, delw, func, params, nout=1):
    """VALFUNC  Bellman optimand f + delta E V(g), with x-derivatives if nout > 1."""
    ns, ds = s.shape
    dx = x.shape[1]
    fo = _call(func, 'f', s, x, None, params)
    v = np.asarray(fo[0], float).reshape(ns).copy()
    if nout > 1:
        vx = np.asarray(fo[1], float).reshape(ns, dx).copy()
    if nout > 2:
        vxx = np.asarray(fo[2], float).reshape(ns, dx, dx).copy()
    for k in range(delw.size):
        go = _call(func, 'g', s, x, _rows(e, k, ns), params)
        g = np.asarray(go[0], float).reshape(ns, ds)
        if nout == 1:
            v += delw[k] * funeval(c, fspace, g)
            continue
        res = fund(c, fspace, g, nderiv=nout - 1)
        gx = np.asarray(go[1], float).reshape(ns, ds, dx)
        v += delw[k] * res[0]
        vx += delw[k] * np.einsum('nd,ndx->nx', res[1], gx)
        if nout > 2:
            gxx = np.asarray(go[2], float).reshape(ns, ds, dx, dx)
            vxx += delw[k] * (np.einsum('nd,ndxy->nxy', res[1], gxx)
                              + np.einsum('ndx,nde,ney->nxy', gx, res[2], gx))
    if nout == 1:
        return v
    if nout == 2:
        return v, vx
    return v, vx, vxx


def _arrayinvb(r, rx, x, xl, xu):
    """ARRAYINVB  Node-by-node Newton step for the bounded FOC (minmax treatment)."""
    p = r.shape[1]
    bl, bu = xl - x, xu - x
    i1, i2 = r <= bl, r >= bu
    b = np.where(i2, bu, np.where(i1, bl, r))
    A = np.where((i1 | i2)[:, :, None], -np.eye(p)[None, :, :], rx)
    return np.linalg.solve(A, b[:, :, None])[:, :, 0]


def _expected_basis(fspace, s, x, e, delw, func, params):
    """sum_k delw_k * funbas(fspace, g(s,x,e_k)): the derivative of the optimand w.r.t. c."""
    ns, ds = s.shape
    G = None
    for k in range(delw.size):
        g = np.asarray(_call(func, 'g', s, x, _rows(e, k, ns), params)[0], float).reshape(ns, ds)
        Bk = delw[k] * funbas(fspace, g)
        G = Bk if G is None else G + Bk
    return G


def _vmax(s, x, c, fspace, model, e, delw, FGX=None, need_vc=False, tol=5e-8, maxit=50):
    """VMAX  Maximize the Bellman optimand at each state. Returns (v, x[, dv/dc])."""
    func, params = model['func'], tuple(model.get('params', ()))
    ns = s.shape[0]
    if FGX is not None:                                # discrete actions
        F, G, X = FGX
        nx = X.shape[0]
        Q = (F + np.asarray(G @ c).ravel()).reshape(nx, ns).T
        j = Q.argmax(axis=1)
        v, xo = Q[np.arange(ns), j], X[j]
        if need_vc:
            return v, xo, G[j * ns + np.arange(ns)]
        return v, xo
    if x is None:                                      # explicit solution for the control
        dv = funeval(c, fspace, s, np.eye(fspace.d, dtype=int))
        x = _as2d(func('x', s, dv.reshape(ns, -1), None, *params))
        v = _valfunc(c, fspace, s, x, e, delw, func, params)
    else:
        xl, xu = func('b', s, x, None, *params)
        xl, xu = _as2d(xl).reshape(x.shape), _as2d(xu).reshape(x.shape)
        x = x.copy()
        for it in range(maxit):
            v, vx, vxx = _valfunc(c, fspace, s, x, e, delw, func, params, nout=3)
            F = np.minimum(np.maximum(vx, xl - x), xu - x)
            if np.all(np.max(np.abs(F), axis=1) < tol):
                break
            dx = -_arrayinvb(F, vxx, x, xl, xu)
            x = x + np.minimum(np.maximum(dx, xl - x), xu - x)
    if need_vc:
        return v, x, _expected_basis(fspace, s, x, e, delw, func, params)
    return v, x


def _getFG(s, fspace, model, e, delw):
    """GETFG  Rewards and discounted expected bases for every (state, discrete action) pair."""
    func, params = model['func'], tuple(model.get('params', ()))
    acts = model['actions']
    X = gridmake(list(acts)) if isinstance(acts, (list, tuple)) else _as2d(acts)
    ss, xx = _gridsplit(s, X)
    F = np.asarray(_call(func, 'f', ss, xx, None, params)[0], float).ravel()
    G = _expected_basis(fspace, ss, xx, e, delw, func, params)
    return F, G, X


class _Fitter:
    """Reusable solver for PhiS * c = v (collocation fit)."""

    def __init__(self, B):
        self.square = B.shape[0] == B.shape[1]
        if (sp.issparse(B) and self.square and B.nnz == B.shape[0]
                and np.all(B.diagonal() == 1)):              # interpolation basis at its own nodes
            self.solve = lambda y: np.array(y, float)
        elif sp.issparse(B) and self.square:
            self.lu = spla.splu(sp.csc_matrix(B))
            self.solve = lambda y: self.lu.solve(np.asarray(y, float))
        else:
            Bd = B.toarray() if sp.issparse(B) else np.asarray(B)
            if self.square:
                lu = la.lu_factor(Bd)
                self.solve = lambda y: la.lu_solve(lu, np.asarray(y, float))
            else:
                pinv = np.linalg.pinv(Bd)
                self.solve = lambda y: pinv @ np.asarray(y, float)

    def __call__(self, y):
        return self.solve(y)


def _solve_lin(A, b):
    if sp.issparse(A):
        return spla.spsolve(sp.csc_matrix(A), b)
    return np.linalg.solve(A, b)


def _minus(A, B):
    if sp.issparse(A) or sp.issparse(B):
        return sp.csc_matrix(A) - sp.csc_matrix(B)
    return A - B


def dpsolve(model, fspace, s=None, v=None, x=None, algorithm='newton', tol=np.sqrt(EPS), maxit=500,
            nres=10, showiters=True, vmax_tol=5e-8, vmax_maxit=50):
    """DPSOLVE  Solve a discrete-time Bellman equation by collocation.

    Returns (c, scoord, v, x, resid) for an infinite horizon:
      c: coefficients; scoord: residual grid (finer in continuous dimensions);
      v, x, resid on that grid, shaped like the grid (F order), x with a trailing
      action axis when dx > 1.
    Returns (c, s, v, x) for a finite horizon (no residual, as in MATLAB):
      c: N x (T+1); s: the nodes; v: ns x (T+1); x: ns x T (dx=1) or ns x dx x T.
    """
    e, w = _shocks(model)
    delw = model['discount'] * w
    T = model.get('horizon', np.inf)
    if T < np.inf:
        algorithm = 'finite'
    func, params = model['func'], tuple(model.get('params', ()))
    explicit = model.get('explicit', False)
    s = gridmake(funnode(fspace)) if s is None else _as2d(s)
    ns, ds = s.shape
    v = np.zeros(ns) if v is None else np.asarray(v, float).ravel()
    PhiS = funbas(fspace, s)
    fit = _Fitter(PhiS)
    c = fit(v)
    FGX = None
    if 'actions' in model:
        FGX = _getFG(s, fspace, model, e, delw)
        x = FGX[2][np.zeros(ns, dtype=int)]
    elif explicit:
        x = None
    elif x is None:
        xl, xu = func('b', s, np.zeros((ns, 1)), None, *params)
        xl, xu = _as2d(xl), _as2d(xu)
        x = np.where(np.isfinite(xl) & np.isfinite(xu), (xl + xu) / 2, np.clip(0.0, xl, xu))
    else:
        x = _as2d(x)
    vm = lambda xx, cc, need: _vmax(s, xx, cc, fspace, model, e, delw, FGX, need, vmax_tol, vmax_maxit)

    import time
    t0 = time.time()
    if algorithm == 'funcit':
        for it in range(1, maxit + 1):
            cold = c
            v, x = vm(None if explicit else x, c, False)
            c = fit(v)
            if np.any(np.isnan(c)):
                raise FloatingPointError('NaNs encountered')
            change = np.max(np.abs(c - cold))
            if showiters:
                print('%4i %10.1e' % (it, change))
            if change < tol:
                break
    elif algorithm == 'newton':
        for it in range(1, maxit + 1):
            cold = c
            v, x, vc = vm(None if explicit else x, c, True)
            c = cold - _solve_lin(_minus(PhiS, vc), np.asarray(PhiS @ c).ravel() - v)
            if np.any(np.isnan(c)):
                raise FloatingPointError('NaNs encountered')
            change = np.max(np.abs(c - cold))
            if showiters:
                print('%4i %10.1e' % (it, change))
            if change < tol:
                break
    elif algorithm == 'finite':
        T = int(T)
        dx = x.shape[1] if x is not None else 1
        xx = np.zeros((ns, dx, T))
        vv = np.zeros((ns, T + 1)); vv[:, T] = v
        cc = np.zeros((fspace.N, T + 1)); cc[:, T] = c
        for t in range(T - 1, -1, -1):
            v, x = vm(None if explicit else x, c, False)
            c = fit(v)
            if np.any(np.isnan(c)):
                raise FloatingPointError('NaNs encountered')
            xx[:, :, t], vv[:, t], cc[:, t] = x, v, c
            if showiters:
                print('Solving for time %i' % (t + 1))
        return cc, s, vv, (xx[:, 0, :] if dx == 1 else xx)
    else:
        raise ValueError("algorithm must be 'newton' or 'funcit'")
    if showiters:
        print('Elapsed Time = %7.2f Seconds' % (time.time() - t0))

    # check that the state transitions stay inside the approximation interval
    snmin, snmax = np.full(ds, np.inf), np.full(ds, -np.inf)
    for k in range(delw.size):
        g = _as2d(_call(func, 'g', s, x, _rows(e, k, ns), params)[0]).reshape(ns, ds)
        snmin, snmax = np.minimum(snmin, g.min(axis=0)), np.maximum(snmax, g.max(axis=0))
    if np.any(snmin < fspace.a - EPS):
        print('Warning: extrapolating beyond smin')
    if np.any(snmax > fspace.b + EPS):
        print('Warning: extrapolating beyond smax')

    # residuals on a finer grid in the continuous dimensions
    cont = np.ones(ds, dtype=bool)
    if 'discretestates' in model:
        cont[np.atleast_1d(model['discretestates'])] = False
    scoord = funnode(fspace)
    nr = fspace.n.copy()
    if ds == 1:
        if cont[0]:
            nr = nres * nr
            scoord = np.linspace(fspace.a[0], fspace.b[0], nr[0])
    else:
        scoord = list(scoord)
        for i in range(ds):
            if cont[i]:
                nr[i] = nres * nr[i]
                scoord[i] = np.linspace(fspace.a[i], fspace.b[i], nr[i])
    sr = gridmake(scoord)
    if FGX is None:
        xg = None if explicit else _as2d(funeval(funfitxy(fspace, s, x), fspace, scoord))
        v, x = _vmax(sr, xg, c, fspace, model, e, delw, None, False, vmax_tol, vmax_maxit)
    else:
        X = FGX[2]
        ss, xa = _gridsplit(sr, X)
        vals = _valfunc(c, fspace, ss, xa, e, delw, func, params).reshape(X.shape[0], sr.shape[0]).T
        j = vals.argmax(axis=1)
        v, x = vals[np.arange(sr.shape[0]), j], X[j]
    resid = v - funeval(c, fspace, scoord)
    shape = tuple(nr)
    dxo = x.shape[1]
    x = x.reshape(shape, order='F') if dxo == 1 else x.reshape(shape + (dxo,), order='F')
    return c, scoord, v.reshape(shape, order='F'), x, resid.reshape(shape, order='F')


def dpsimul(model, ss, nper, sres, xres, rng=None, nearest=False):
    """DPSIMUL  Monte Carlo simulation of the controlled process using the policy xres on grid sres.

    ss : initial states (nrep x ds; a vector when ds=1). Policies are interpolated linearly
         (MINTERP), or with nearest=True by nearest grid point (DPSIMUL_DISCRETE_ACTION).
    Returns (ssim, xsim) of shape nrep x ds x (nper+1), squeezed when ds or dx is 1.
    """
    rng = np.random.default_rng() if rng is None else rng
    interp = mnearest if nearest else minterp
    T = model.get('horizon', np.inf)
    e, w = _shocks(model)
    func, params = model['func'], tuple(model.get('params', ()))
    nper = int(min(nper, T))
    ds = len(sres) if isinstance(sres, (list, tuple)) else 1
    ss = np.asarray(ss, float).reshape(-1, ds)
    nrep = ss.shape[0]
    Nst = gridmake(sres).shape[0]
    xres = np.asarray(xres, float)
    if T < np.inf:
        X3 = xres.reshape(Nst, 1, int(T)) if xres.ndim == 2 else xres.reshape(Nst, -1, int(T))
        dx = X3.shape[1]
    else:
        dx = xres.size // Nst
        X2 = xres.reshape(Nst, dx, order='F')
    ssim = np.zeros((nrep, ds, nper + 1))
    xsim = np.zeros((nrep, dx, nper + 1))
    for t in range(nper + 1):
        ssim[:, :, t] = ss
        if T < np.inf and t == nper:
            break
        xx = _as2d(interp(sres, X3[:, :, t] if T < np.inf else X2, ss)).reshape(nrep, dx)
        xsim[:, :, t] = xx
        ee = e[discrand(nrep, w, rng)]
        ss = _as2d(_call(func, 'g', ss, xx, ee, params)[0]).reshape(nrep, ds)
    if T < np.inf:
        xsim = xsim[:, :, :-1]
    if ds == 1:
        ssim = ssim[:, 0, :]
    if dx == 1:
        xsim = xsim[:, 0, :]
    return ssim, xsim


def dpsimul_discrete_action(model, ss, nper, sres, xres, rng=None):
    """DPSIMUL_DISCRETE_ACTION  dpsimul with the policy taken at the nearest grid point."""
    return dpsimul(model, ss, nper, sres, xres, rng=rng, nearest=True)


def dpstst(model, nsmooth, nnodes, scoord, x):
    """DPSTST  Invariant (steady-state) distribution of a 1-D controlled state. Returns (smid, p, xx)."""
    e, w = _shocks(model)
    func, params = model['func'], tuple(model.get('params', ()))
    scoord = np.asarray(scoord, float).ravel()
    smin, smax = scoord[0], scoord[-1]
    swid = (smax - smin) / nnodes
    smid = np.linspace(smin + swid / 2, smax - swid / 2, nnodes)
    ss = smid[:, None]
    q = np.ones(nnodes)
    for t in range(nsmooth):
        xx = _as2d(minterp(scoord, x, ss))
        Z = gridmake(np.hstack([ss, xx]), e)
        ss = _as2d(_call(func, 'g', Z[:, :1], Z[:, 1:2], Z[:, 2:], params)[0])
        q = np.outer(q, w).ravel(order='F')
    nobs = w.size ** nsmooth
    ss = ss.reshape(nnodes, nobs, order='F')
    q = q.reshape(nnodes, nobs, order='F')
    p = np.zeros((nnodes, nnodes))
    rows = np.arange(nnodes)
    for j in range(nobs):
        i = np.minimum(np.maximum(np.ceil((ss[:, j] - smin) / swid).astype(int), 1), nnodes) - 1
        p[rows, i] += q[rows, j]
    p = markov(p)
    return smid, (p[:, 0] if p.shape[1] == 1 else p), minterp(scoord, x, smid)


def _fd_s(func, flag, s, x, e, params, which=0, h=EPS ** (1 / 3)):
    """Central-difference derivative of output `which` of func w.r.t. the state (row vectors)."""
    s = np.asarray(s, float).reshape(1, -1)
    cols = []
    for j in range(s.shape[1]):
        hj = h * max(abs(s[0, j]), 1)
        sp1, sm1 = s.copy(), s.copy()
        sp1[0, j] += hj; sm1[0, j] -= hj
        f1 = np.asarray(_call(func, flag, sp1, x, e, params)[which], float).ravel()
        f0 = np.asarray(_call(func, flag, sm1, x, e, params)[which], float).ravel()
        cols.append((f1 - f0) / (sp1[0, j] - sm1[0, j]))
    return np.column_stack(cols)


def dpss(model, s0, x0, lambda0):
    """DPSS  Deterministic (certainty-equivalent) steady state: returns (sstar, xstar, lambdastar)."""
    e, w = _shocks(model)
    ebar = (w @ e).reshape(1, -1)
    func, params, delta = model['func'], tuple(model.get('params', ())), model['discount']
    s0, x0, l0 = np.ravel(s0), np.ravel(x0), np.ravel(lambda0)
    ds, dx = s0.size, x0.size

    def res(theta):
        se, xe, le = theta[:ds].reshape(1, ds), theta[ds:ds + dx].reshape(1, dx), theta[ds + dx:]
        fo = _call(func, 'f', se, xe, ebar, params)
        go = _call(func, 'g', se, xe, ebar, params)
        fx = np.asarray(fo[1], float).reshape(dx)
        g = np.asarray(go[0], float).reshape(ds)
        gx = np.asarray(go[1], float).reshape(ds, dx)
        fs = _fd_s(func, 'f', se, xe, ebar, params).reshape(ds)
        gs = _fd_s(func, 'g', se, xe, ebar, params).reshape(ds, ds)
        rx = fx + delta * le @ gx
        a, b = func('b', se, xe, ebar, *params)
        rx = np.minimum(np.maximum(rx, np.ravel(a) - xe.ravel()), np.ravel(b) - xe.ravel())
        return np.r_[se.ravel() - g, rx, le - (fs + delta * le @ gs)]

    theta = broyden(res, np.r_[s0, x0, l0], maxit=100)
    return theta[:ds], theta[ds:ds + dx], theta[ds + dx:]


def lqapprox(model, s, sstar, xstar, pstar, ss=True):
    """LQAPPROX  Linear-quadratic approximation around the steady state (Riccati iteration).

    Returns (vlq, xlq, plq, sstar, xstar, pstar). With ss=True the steady state is first
    refined by DPSS. MATLAB's default QZ solve gives the same stable solution.
    """
    e, w = _shocks(model)
    ebar = (w @ e).reshape(1, -1)
    func, params, delta = model['func'], tuple(model.get('params', ())), model['discount']
    if ss:
        sstar, xstar, pstar = dpss(model, sstar, xstar, pstar)
    sstar, xstar, pstar = np.ravel(sstar), np.ravel(xstar), np.ravel(pstar)
    ds, dx = sstar.size, xstar.size
    S1, X1 = sstar.reshape(1, ds), xstar.reshape(1, dx)
    fo = _call(func, 'f', S1, X1, ebar, params)
    go = _call(func, 'g', S1, X1, ebar, params)
    f0 = float(np.ravel(fo[0])[0])
    fxx = np.asarray(fo[2], float).reshape(dx, dx)
    gx = np.asarray(go[1], float).reshape(ds, dx)
    fs = _fd_s(func, 'f', S1, X1, ebar, params).reshape(1, ds)
    fxs = _fd_s(func, 'f', S1, X1, ebar, params, which=1).reshape(dx, ds)
    gs = _fd_s(func, 'g', S1, X1, ebar, params).reshape(ds, ds)
    fss = fdjac(lambda z: _fd_s(func, 'f', z.reshape(1, ds), X1, ebar, params).ravel(), sstar).reshape(ds, ds)
    if ds == dx and np.linalg.cond(gx.T @ gx) <= 1e10:
        Delta = -np.linalg.solve(delta * gx.T @ gx, (delta * gs.T @ gx) @ (delta * gx.T @ gs) + delta * gs.T @ gs - fxx.T)
    else:
        Delta = np.eye(ds)
    for it in range(200):
        Dold = Delta
        temp = delta * gx.T @ Delta @ gs + fxs
        Gamma = -np.linalg.solve(delta * gx.T @ Delta @ gx + fxx, temp)
        Delta = fss + delta * gs.T @ Delta @ gs + temp.T @ Gamma
        if np.max(np.abs(Delta - Dold)) < 1e-8:
            break
    sd = _as2d(s) - sstar[None, :]
    xlq = xstar[None, :] + sd @ Gamma.T
    plq = pstar[None, :] + sd @ Delta.T
    vlq = f0 / (1 - delta) + sd @ pstar + 0.5 * np.sum(sd * (sd @ Delta.T), axis=1)
    return vlq, xlq, plq, sstar, xstar, pstar


def dpcheck(model, s, x, e=None):
    """DPCHECK  Compare analytic x-derivatives of f and g with finite differences."""
    func, params = model['func'], tuple(model.get('params', ()))
    if e is None:
        E, w = _shocks(model)
        e = w @ E
    s, x, e = _as2d(np.ravel(s)).T, _as2d(np.ravel(x)).T, _as2d(np.ravel(e)).T
    h = EPS ** (1 / 3) * max(abs(x[0, 0]), 1)

    def fdx(flag, which):
        xp, xm = x + h, x - h
        return ((np.asarray(_call(func, flag, s, xp, e, params)[which], float)
                 - np.asarray(_call(func, flag, s, xm, e, params)[which], float)) / (xp - xm)).ravel()

    fo, go = _call(func, 'f', s, x, e, params), _call(func, 'g', s, x, e, params)
    err = np.array([np.max(np.abs(np.ravel(fo[1]) - fdx('f', 0))), np.max(np.abs(np.ravel(fo[2]) - fdx('f', 1))),
                    np.max(np.abs(np.ravel(go[1]) - fdx('g', 0))), np.max(np.abs(np.ravel(go[2]) - fdx('g', 1)))])
    if err.max() > 1e-4:
        print('Possible Error in Derivatives. Discrepancies in derivatives =', err)
    return err


# ==============================================================================================
# 7. Continuous-time stochastic control
# ==============================================================================================

def _ctbase2(sigma, cache, d):
    """CTBASEMAKE(sigma, bases, 2): sum over i<=j of Sigma_ij * Phi_ij with Sigma = vech(sigma sigma')."""
    ns = sigma.shape[0]
    sigma = sigma.reshape(ns, d, d)
    E = np.eye(d, dtype=int)
    B = None
    for i in range(d):
        for j in range(i, d):
            coef = (sigma[:, i, :] ** 2).sum(axis=1) / 2 if i == j else (sigma[:, i, :] * sigma[:, j, :]).sum(axis=1)
            if np.any(coef != 0):
                term = sp.diags(coef) @ cache.matrix(E[i] + E[j])
                B = term if B is None else B + term
    return 0 if B is None else B


def scsolve(model, fspace, snodes=None, v=None, x=None, maxit=100, tol=np.sqrt(EPS), nres=10, showiters=True):
    """SCSOLVE  Solve a continuous-time stochastic control problem by collocation and policy iteration.

    Returns (cv, scoord, v, x, resid) with v, x, resid on a refined uniform grid (nres*n+1 points per dimension).
    """
    d, n = fspace.d, fspace.n
    snodes = funnode(fspace) if snodes is None else snodes
    S = gridmake(snodes)
    func, params = model['func'], tuple(model.get('params', ()))
    cache = _BasisCache(fspace, snodes)
    E = np.eye(d, dtype=int)
    B0 = cache.matrix(np.zeros(d, dtype=int))
    Phi1 = [cache.matrix(E[i]) for i in range(d)]
    dense = lambda M: M.toarray() if sp.issparse(M) else np.asarray(M)
    B = sp.diags(np.ravel(func('rho', S, None, None, *params))) @ B0
    sigma = func('sigma', S, None, None, *params)
    if sigma is not None:
        B = B - _ctbase2(np.asarray(sigma, float), cache, d)
    B, Phi1, B0d = dense(B), [dense(P) for P in Phi1], dense(B0)

    def drift_op(g):
        g = _as2d(g).reshape(S.shape[0], d)
        return sum(g[:, [i]] * Phi1[i] for i in range(d))

    if v is None and x is not None:
        f = np.ravel(func('f', S, x, None, *params))
        cv = np.linalg.solve(B - drift_op(func('g', S, x, None, *params)), f)
        v = B0d @ cv
    elif v is None:
        cv = np.zeros(S.shape[0]); v = B0d @ cv
    else:
        cv = funfitxy(fspace, snodes, np.ravel(v)); v = B0d @ cv
    for it in range(1, maxit + 1):
        v0 = v
        Vs = np.column_stack([P @ cv for P in Phi1])
        x = func('x', S, None, Vs, *params)
        f = np.ravel(func('f', S, x, None, *params))
        cv = np.linalg.solve(B - drift_op(func('g', S, x, None, *params)), f)
        v = B0d @ cv
        if np.any(~np.isfinite(v)):
            raise FloatingPointError('NaNs or Infs encountered')
        err = np.max(np.abs(v - v0))
        if showiters:
            print('%3i %12.4e' % (it, err))
        if err < tol:
            break
    else:
        print('Algorithm did not converge. Maximum error: %g' % err)

    if d == 1:
        nr = (nres * n + 1)
        scoord = np.linspace(fspace.a[0], fspace.b[0], nr[0])
    else:
        nr = nres * n + 1
        scoord = [np.linspace(fspace.a[i], fspace.b[i], nr[i]) for i in range(d)]
    rc = _BasisCache(fspace, scoord)
    Sr = gridmake(scoord)
    v = rc.matrix(np.zeros(d, dtype=int)) @ cv
    Vs = np.column_stack([rc.matrix(E[i]) @ cv for i in range(d)])
    x = func('x', Sr, None, Vs, *params)
    f = np.ravel(func('f', Sr, x, None, *params))
    rho = np.ravel(func('rho', Sr, x, None, *params))
    g = _as2d(func('g', Sr, x, None, *params)).reshape(-1, d)
    resid = rho * v - f - (Vs * g).sum(axis=1)
    sig = func('sigma', Sr, None, None, *params)
    if sig is not None:
        resid = resid - _ctbase2(np.asarray(sig, float), rc, d) @ cv
    shape = tuple(nr)
    x = _as2d(x)
    xo = x.reshape(shape, order='F') if x.shape[1] == 1 else x.reshape(shape + (x.shape[1],), order='F')
    return cv, scoord, v.reshape(shape, order='F'), xo, np.asarray(resid).reshape(shape, order='F')


def ctsteadystate(model, fspace, cv):
    """CTSTEADYSTATE  Deterministic steady state of the controlled drift: g(s, x(s)) = 0."""
    func, params = model['func'], tuple(model.get('params', ()))
    d = fspace.d

    def drift(s):
        S = s.reshape(1, d)
        Vs = np.array([[funeval(cv, fspace, S, np.eye(d, dtype=int)[i])[0] for i in range(d)]])
        return np.ravel(func('g', S, func('x', S, None, Vs, *params), None, *params))

    sstar = broyden(drift, (fspace.a + fspace.b) / 2)
    S = sstar.reshape(1, d)
    Vs = np.array([[funeval(cv, fspace, S, np.eye(d, dtype=int)[i])[0] for i in range(d)]])
    return sstar, np.ravel(func('x', S, None, Vs, *params))


def itodensity(model, fspace, cv=None):
    """ITODENSITY  Long-run density of a 1-D (controlled) Ito process. Returns (c, Ex)."""
    func, params = model['func'], tuple(model.get('params', ()))
    s = funnode(fspace)
    S = s.reshape(-1, 1)
    if cv is None:
        mu, sigma = func('mu', S, *params), func('sigma', S, *params)
    else:
        x = func('x', S, None, _as2d(funeval(cv, fspace, s, 1)), *params)
        mu, sigma = func('g', S, x, None, *params), func('sigma', S, x, None, *params)
    mu, sigma2 = np.ravel(mu), np.ravel(sigma) ** 2
    c = funfitxy(fspace, s, mu / sigma2)
    temp = 2 * funeval(c, fspace, s, -1)
    temp = temp - temp.max()
    p = np.exp(temp) / sigma2
    c = funfitxy(fspace, s, p)
    const = funeval(c, fspace, np.array([fspace.b[0]]), -1)[0]
    c = c / const
    Ex = funeval(funfitxy(fspace, s, s * p / const), fspace, np.array([fspace.b[0]]), -1)[0]
    return c, Ex
