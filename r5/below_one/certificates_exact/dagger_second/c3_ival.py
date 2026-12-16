"""C3 second check: own interval layer.
Basic ops (+,-,*,/,int powers,sqrt,sin,cos,pi) use mpmath.iv (directed rounding, libmpi).
Monotone acos/asin/atan are OWN wrappers: endpoints evaluated at prec+40 bits, then padded
outward by 2^-(prec-12) (>> evaluation error), so every enclosure is outward-rounded.
A sympy expression is compiled into a closure tree evaluated in this arithmetic
(no lambdify, no floats: sympy Rationals become exact intervals)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # sibling modules under python -I
import sympy as sp, mpmath
from mpmath import iv, mpf
PREC = 120
iv.prec = PREC
mpmath.mp.prec = 300          # box endpoints / midpoints kept exactly (>= 2*PREC bits)
def lo(x): return mpmath.mpf(x._mpi_[0])   # exact lower endpoint of an iv interval
def hi(x): return mpmath.mpf(x._mpi_[1])   # exact upper endpoint
PAD = mpf(2) ** (-(PREC - 12))

def _mono(fun, x, increasing, lo_dom=None, hi_dom=None):
    a, b = lo(x), hi(x)                     # exact endpoints (<= 300 bits)
    if lo_dom is not None and a < lo_dom: raise ValueError("domain")
    if hi_dom is not None and b > hi_dom: raise ValueError("domain")
    with mpmath.workprec(340):              # inputs exact, outputs accurate to ~2^-330
        fa, fb = fun(a), fun(b)
        flo, fhi = (fa, fb) if increasing else (fb, fa)
        flo = flo - PAD * (1 + abs(flo)); fhi = fhi + PAD * (1 + abs(fhi))
    return iv.mpf([flo, fhi])

def iacos(x): return _mono(mpmath.acos, x, False, -1, 1)
def iasin(x): return _mono(mpmath.asin, x, True, -1, 1)
def iatan(x): return _mono(mpmath.atan, x, True)

def ipow(x, e):
    if e.is_Integer:
        n = int(e)
        if n >= 0: return x ** n          # iv handles even powers as squares
        return 1 / (x ** (-n))
    if e.is_Rational and e.q == 2:
        if lo(x) < 0: raise ValueError("sqrt of negative")
        r = iv.sqrt(x); n = int(e.p)
        return r ** n if n > 0 else 1 / (r ** (-n))
    raise NotImplementedError(e)

def compile_expr(expr, syms):
    idx = {s: i for i, s in enumerate(syms)}
    cache = {}
    def comp(e):
        if e in cache: return cache[e]
        if e.is_Symbol:
            i = idx[e]; f = lambda v, i=i: v[i]
        elif e.is_Integer or e.is_Rational:
            c = iv.mpf(int(e.p)) / iv.mpf(int(e.q)); f = lambda v, c=c: c
        elif e is sp.pi:
            f = lambda v: iv.pi
        elif e.is_Add:
            fs = [comp(a) for a in e.args]
            def f(v, fs=fs):
                r = fs[0](v)
                for g in fs[1:]: r = r + g(v)
                return r
        elif e.is_Mul:
            fs = [comp(a) for a in e.args]
            def f(v, fs=fs):
                r = fs[0](v)
                for g in fs[1:]: r = r * g(v)
                return r
        elif e.is_Pow:
            fb = comp(e.args[0]); ex = e.args[1]
            f = lambda v, fb=fb, ex=ex: ipow(fb(v), ex)
        elif isinstance(e, sp.cos):
            fa = comp(e.args[0]); f = lambda v, fa=fa: iv.cos(fa(v))
        elif isinstance(e, sp.sin):
            fa = comp(e.args[0]); f = lambda v, fa=fa: iv.sin(fa(v))
        elif isinstance(e, sp.acos):
            fa = comp(e.args[0]); f = lambda v, fa=fa: iacos(fa(v))
        elif isinstance(e, sp.asin):
            fa = comp(e.args[0]); f = lambda v, fa=fa: iasin(fa(v))
        elif isinstance(e, sp.atan):
            fa = comp(e.args[0]); f = lambda v, fa=fa: iatan(fa(v))
        else:
            raise NotImplementedError(type(e))
        cache[e] = f
        return f
    return comp(expr)

def certify_sign(F, box, sign, maxdepth=40, maxboxes=200000, scale=None, label=""):
    """Prove sign*F > 0 on box (list of (lo,hi) mpf pairs) by bisection.
    Returns (n_ok, n_failed, min lower bound of sign*F over accepted boxes)."""
    box = [(mpmath.mpf(a), mpmath.mpf(b)) for a, b in box]
    stack = [(box, 0)]; ok = 0; failed = 0; worst = None; nb = 0
    scale = scale or [1] * len(box)
    while stack:
        b, d = stack.pop(); nb += 1
        if nb > maxboxes: failed += len(stack) + 1; break
        v = [iv.mpf([bl_, bh_]) for bl_, bh_ in b]
        try:
            y = F(v); y = y if sign > 0 else -y
            good = lo(y) > 0
        except (ValueError, ZeroDivisionError):
            good = False; y = None
        if good:
            ok += 1
            worst = lo(y) if worst is None or lo(y) < worst else worst
            continue
        if d >= maxdepth:
            failed += 1; continue
        k = max(range(len(b)), key=lambda i: (b[i][1] - b[i][0]) / scale[i])
        bl, bh = b[k]; mid = (bl + bh) / 2
        b1 = list(b); b1[k] = (bl, mid); b2 = list(b); b2[k] = (mid, bh)
        stack.append((b1, d + 1)); stack.append((b2, d + 1))
    return ok, failed, worst
