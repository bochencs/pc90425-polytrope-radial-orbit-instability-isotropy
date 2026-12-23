#!/usr/bin/env python3
"""Self-contained, deterministic, pure-stdlib verification suite for PC-90425.

Zero external dependencies (Python 3 standard library only).
Uses strict outward-rounded IEEE-754 binary64 interval arithmetic (math.nextafter)
with pure-Taylor certified exp/ln/sin/cos (zero reliance on platform libm
transcendentals) and 34-digit directed-rounding Decimal arithmetic for fundamental
constants and Gamma values.

Checks performed:
  Check 1: Validated 2D Lohner QR Taylor-5/2 ODE enclosures for s in
           {0, 2/3, 1/3, 0.15, 0.10, 0.05}, enclosing R_s, M_tot(s),
           sup(r^2 nu_s), and the elementary growth-rate ceiling lam_+^elem(s).
  Check 2: Uniqueness of ell = 2 via M_P = sup(r^2 nu_0) and the Hilbert-Schmidt
           trace bound Tr(N_4^{-1/2} S N_4^{-1/2}), certifying Lambda_4 and Lambda_{>=6}.
  Check 3: Certified two-sided enclosures of Lambda_2^slow, c_*^slow, Lambda_2,
           and c_* = log(1 + 1/Lambda_2) via ground-state Rayleigh lower bounds,
           Collatz-Wielandt + rank-1 H upper bounds, and the 1D Hardy inequality,
           certifying Lambda_2 > Lambda_4 > Lambda_{>=6} and c_*^slow > c_*.
  Check 4: Certified explicit ell = 2 growing modes lambda_*(s) in (lam_-, lam_+^elem(s))
           for s = 2/3, 1/3, 0.15, 0.10, and 0.05 via exact analytical-h resonant
           integration and universal phase-space frequency gap d_rig(s).
  Check 5: Exact rational / algebraic identity checks over Q supporting Theorems 1-4.
"""
import decimal
from decimal import Decimal
from fractions import Fraction
import math
import sys

# ==============================================================================
# 0. STRICT DIRECTED-ROUNDING ARITHMETIC (DECIMAL + IEEE-754 OUTWARD FIV)
# ==============================================================================
assert sys.float_info.radix == 2 and sys.float_info.mant_dig == 53, "Requires IEEE-754 binary64"
INF = math.inf
NINF = -math.inf
NA = math.nextafter

DEC_PREC = 34
DCTX_LO = decimal.Context(prec=DEC_PREC, rounding=decimal.ROUND_FLOOR)
DCTX_HI = decimal.Context(prec=DEC_PREC, rounding=decimal.ROUND_CEILING)


def dec_to_fiv_bounds(d_lo, d_hi):
    fl = float(d_lo)
    fh = float(d_hi)
    while Decimal.from_float(fl) > d_lo:
        fl = NA(fl, NINF)
    while Decimal.from_float(fh) < d_hi:
        fh = NA(fh, INF)
    return fl, fh


class DIV:
    """34-digit directed-rounding Decimal interval (for constants, Gamma, and self-tests)."""
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        if hi is None:
            if isinstance(lo, DIV):
                self.lo, self.hi = lo.lo, lo.hi
            else:
                d = lo if isinstance(lo, Decimal) else Decimal(str(lo))
                self.lo = DCTX_LO.plus(d)
                self.hi = DCTX_HI.plus(d)
        else:
            self.lo = lo
            self.hi = hi
            assert self.lo <= self.hi

    @staticmethod
    def rat(p, q):
        dp, dq = Decimal(p), Decimal(q)
        return DIV(DCTX_LO.divide(dp, dq), DCTX_HI.divide(dp, dq))

    def __neg__(self):
        return DIV(-self.hi, -self.lo)

    def __add__(self, o):
        if not isinstance(o, DIV):
            o = DIV(o)
        return DIV(DCTX_LO.add(self.lo, o.lo), DCTX_HI.add(self.hi, o.hi))

    def __sub__(self, o):
        if not isinstance(o, DIV):
            o = DIV(o)
        return DIV(DCTX_LO.subtract(self.lo, o.hi), DCTX_HI.subtract(self.hi, o.lo))

    def __mul__(self, o):
        if not isinstance(o, DIV):
            o = DIV(o)
        a, b, c, d = self.lo, self.hi, o.lo, o.hi
        ps = (DCTX_LO.multiply(a, c), DCTX_LO.multiply(a, d),
              DCTX_LO.multiply(b, c), DCTX_LO.multiply(b, d))
        qs = (DCTX_HI.multiply(a, c), DCTX_HI.multiply(a, d),
              DCTX_HI.multiply(b, c), DCTX_HI.multiply(b, d))
        return DIV(min(ps), max(qs))

    def __truediv__(self, o):
        if not isinstance(o, DIV):
            o = DIV(o)
        assert o.lo > 0 or o.hi < 0
        return self * DIV(DCTX_LO.divide(Decimal(1), o.hi), DCTX_HI.divide(Decimal(1), o.lo))

    def sqrt(self):
        return DIV(DCTX_LO.sqrt(self.lo), DCTX_HI.sqrt(self.hi))

    def ln(self):
        return DIV(DCTX_LO.ln(self.lo), DCTX_HI.ln(self.hi))

    def exp(self):
        return DIV(DCTX_LO.exp(self.lo), DCTX_HI.exp(self.hi))

    def to_fiv(self):
        fl, fh = dec_to_fiv_bounds(self.lo, self.hi)
        return FIV(fl, fh)


def _div_atan_inv(m, terms=30):
    m2 = m * m
    s = DIV(0)
    sign = 1
    p = m
    for k in range(terms):
        t = DIV.rat(1, (2 * k + 1) * p)
        s = s + t if sign > 0 else s - t
        sign = -sign
        p *= m2
    rem = DIV.rat(1, (2 * terms + 1) * p)
    return s + DIV(-rem.hi, rem.hi)


DPI = (DIV(4) * _div_atan_inv(5, 30) - _div_atan_inv(239, 12)) * DIV(4)
DLN2 = DIV(2).ln()


def div_gamma_pos(x_div):
    """Rigorous Stirling-series enclosure of Gamma(x) for x > 0."""
    N = 14
    z = x_div + DIV(N)
    iz = DIV(1) / z
    iz2 = iz * iz
    t1 = iz * DIV.rat(1, 12)
    t2 = iz * iz2 * DIV.rat(-1, 360)
    t3 = iz * iz2 * iz2 * DIV.rat(1, 1260)
    t4 = iz * iz2 * iz2 * iz2 * DIV.rat(-1, 1680)
    rem_hi = (iz * iz2 * iz2 * iz2 * iz2 * DIV.rat(1, 1188)).hi
    ln_g = ((z - DIV.rat(1, 2)) * z.ln() - z
            + DIV.rat(1, 2) * (DIV(2) * DPI).ln()
            + t1 + t2 + t3 + t4 + DIV(Decimal(0), rem_hi))
    g = ln_g.exp()
    prod = DIV(1)
    for k in range(N):
        prod = prod * (x_div + DIV(k))
    return g / prod


class FIV:
    """Outward-rounded IEEE-754 binary64 interval."""
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi=None):
        if hi is None:
            if isinstance(lo, FIV):
                self.lo, self.hi = lo.lo, lo.hi
            elif isinstance(lo, float):
                self.lo, self.hi = lo, lo
            elif isinstance(lo, int):
                f = float(lo)
                self.lo, self.hi = f, f
            elif isinstance(lo, str):
                d = Decimal(lo)
                self.lo, self.hi = dec_to_fiv_bounds(d, d)
            else:
                raise TypeError(type(lo))
        else:
            if lo > hi:
                raise ValueError(f"Bad FIV [{lo}, {hi}]")
            self.lo = lo
            self.hi = hi

    @staticmethod
    def rat(p, q):
        return DIV.rat(p, q).to_fiv()

    def __repr__(self):
        return f"[{self.lo:.10f}, {self.hi:.10f}]"

    def width(self):
        return NA(self.hi - self.lo, INF)

    def mid(self):
        return 0.5 * (self.lo + self.hi)

    def __neg__(self):
        return FIV(-self.hi, -self.lo)

    def __add__(self, o):
        if not isinstance(o, FIV):
            o = FIV(o)
        return FIV(NA(self.lo + o.lo, NINF), NA(self.hi + o.hi, INF))

    __radd__ = __add__

    def __sub__(self, o):
        if not isinstance(o, FIV):
            o = FIV(o)
        return FIV(NA(self.lo - o.hi, NINF), NA(self.hi - o.lo, INF))

    def __rsub__(self, o):
        if not isinstance(o, FIV):
            o = FIV(o)
        return FIV(NA(o.lo - self.hi, NINF), NA(o.hi - self.lo, INF))

    def __mul__(self, o):
        if not isinstance(o, FIV):
            o = FIV(o)
        a, b, c, d = self.lo, self.hi, o.lo, o.hi
        if a >= 0.0 and c >= 0.0:
            return FIV(0.0 if (a == 0.0 or c == 0.0) else NA(a * c, NINF),
                       0.0 if (b == 0.0 or d == 0.0) else NA(b * d, INF))
        p1, p2, p3, p4 = a * c, a * d, b * c, b * d
        return FIV(NA(min(p1, p2, p3, p4), NINF), NA(max(p1, p2, p3, p4), INF))

    __rmul__ = __mul__

    def __truediv__(self, o):
        if not isinstance(o, FIV):
            o = FIV(o)
        if o.lo <= 0.0 <= o.hi:
            raise ZeroDivisionError(f"FIV div by zero: {o}")
        return self * FIV(NA(1.0 / o.hi, NINF), NA(1.0 / o.lo, INF))

    def __rtruediv__(self, o):
        if not isinstance(o, FIV):
            o = FIV(o)
        return o / self

    def sqr(self):
        a, b = self.lo, self.hi
        if a >= 0.0:
            return FIV(0.0 if a == 0.0 else NA(a * a, NINF),
                       0.0 if b == 0.0 else NA(b * b, INF))
        if b <= 0.0:
            return FIV(0.0 if b == 0.0 else NA(b * b, NINF), NA(a * a, INF))
        m = max(-a, b)
        return FIV(0.0, NA(m * m, INF))

    def sqrt(self):
        if self.hi < 0.0:
            raise ValueError(f"sqrt of negative {self}")
        return FIV(0.0 if self.lo <= 0.0 else max(0.0, NA(math.sqrt(self.lo), NINF)),
                   0.0 if self.hi <= 0.0 else NA(math.sqrt(self.hi), INF))

    def pow_int(self, n):
        if n == 0:
            return FIV(1.0, 1.0)
        if n == 1:
            return self
        if n == 2:
            return self.sqr()
        if n == 3:
            return self * self.sqr()
        if n == 4:
            return self.sqr().sqr()
        if n == 5:
            return self * self.sqr().sqr()
        if n < 0:
            return FIV(1.0, 1.0) / self.pow_int(-n)
        if n % 2 == 0:
            return self.sqr().pow_int(n // 2)
        return self * self.sqr().pow_int((n - 1) // 2)

    def hull(self, o):
        return FIV(min(self.lo, o.lo), max(self.hi, o.hi))


F0 = FIV(0.0, 0.0)
F1 = FIV(1.0, 1.0)
F2 = FIV(2.0, 2.0)
FHALF = FIV(0.5, 0.5)
FPI = DPI.to_fiv()
FHALF_PI = (DPI * DIV.rat(1, 2)).to_fiv()
FTWO_PI = (DPI * DIV(2)).to_fiv()
FLN2 = DLN2.to_fiv()

_INV_INT = [None] + [FIV.rat(1, k) for k in range(1, 600)]
_INV_FACT = [FIV.rat(1, math.factorial(k)) for k in range(22)]
_SIN_INV = [None] + [FIV.rat(1, (2 * k) * (2 * k + 1)) for k in range(1, 12)]
_COS_INV = [None] + [FIV.rat(1, (2 * k - 1) * (2 * k)) for k in range(1, 12)]


def fiv_exp_pt(x):
    k = round(x / 0.6931471805599453)
    r = FIV(x) - FIV(k) * FLN2
    s = F1
    term = F1
    for j in range(1, 14):
        term = term * r * _INV_INT[j]
        s = s + term
    rmax = max(abs(r.lo), abs(r.hi))
    rem = (FIV(rmax).pow_int(14) * _INV_FACT[14] * F2).hi
    res = s + FIV(-rem, rem)
    lo_s = max(0.0, math.ldexp(res.lo, k))
    hi_s = math.ldexp(res.hi, k)
    if k < -900:
        lo_s = max(0.0, NA(lo_s, NINF))
        hi_s = NA(hi_s, INF)
    return FIV(lo_s, max(lo_s, hi_s))


def fiv_exp(iv):
    return FIV(fiv_exp_pt(iv.lo).lo, fiv_exp_pt(iv.hi).hi)


def fiv_ln_pt(x):
    assert x > 0.0
    m, k = math.frexp(x)
    if m < 0.7071067811865476:
        m = m * 2.0
        k -= 1
    t = (FIV(m) - F1) / (FIV(m) + F1)
    t2 = t.sqr()
    s = t
    tp = t
    for j in range(1, 11):
        tp = tp * t2
        s = s + tp * _INV_INT[2 * j + 1]
    tmax = max(abs(t.lo), abs(t.hi))
    rem = (F2 * FIV(tmax).pow_int(23) / (FIV(23.0) * (F1 - FIV(tmax).sqr()))).hi
    return F2 * s + FIV(-rem, rem) + FIV(k) * FLN2


def fiv_ln(iv):
    assert iv.lo > 0.0
    return FIV(fiv_ln_pt(iv.lo).lo, fiv_ln_pt(iv.hi).hi)


def fiv_pow_pos(base_iv, exp_iv):
    if not isinstance(exp_iv, FIV):
        exp_iv = FIV(exp_iv)
    assert base_iv.hi >= 0.0
    if base_iv.hi == 0.0:
        return F0
    if exp_iv.lo == exp_iv.hi:
        e = exp_iv.lo
        if e == 1.0:
            return base_iv
        if e == 2.0:
            return base_iv.sqr()
        if e == 3.0:
            return base_iv.pow_int(3)
        if e == 0.5:
            return base_iv.sqrt()
        if e == 1.5:
            return base_iv * base_iv.sqrt()
        if e == 2.5:
            return base_iv.sqr() * base_iv.sqrt()
    if base_iv.lo > 0.0:
        return fiv_exp(exp_iv * fiv_ln(base_iv))
    return FIV(0.0, fiv_exp(exp_iv * fiv_ln_pt(base_iv.hi)).hi)


def fiv_sin_pt(x):
    xv = FIV(x)
    x2 = xv.sqr()
    s = xv
    term = xv
    for k in range(1, 10):
        term = term * x2 * _SIN_INV[k]
        s = s - term if (k & 1) else s + term
    rem = (term * x2 * _SIN_INV[10]).hi
    return FIV(max(0.0, NA(s.lo - rem, NINF)), min(1.0, NA(s.hi + rem, INF)))


def fiv_cos_pt(x):
    xv = FIV(x)
    x2 = xv.sqr()
    s = F1
    term = F1
    for k in range(1, 10):
        term = term * x2 * _COS_INV[k]
        s = s - term if (k & 1) else s + term
    rem = (term * x2 * _COS_INV[10]).hi
    return FIV(max(0.0, NA(s.lo - rem, NINF)), min(1.0, NA(s.hi + rem, INF)))


def fiv_sin_0_pi2(iv):
    return FIV(fiv_sin_pt(max(0.0, iv.lo)).lo, fiv_sin_pt(min(FHALF_PI.hi, iv.hi)).hi)


def fiv_cos_0_pi2(iv):
    return FIV(fiv_cos_pt(min(FHALF_PI.hi, iv.hi)).lo, fiv_cos_pt(max(0.0, iv.lo)).hi)


def fiv_cos_any(iv):
    k = math.floor(iv.lo / FTWO_PI.hi)
    z = iv - FIV(k) * FTWO_PI
    while z.lo < 0.0:
        z = z + FTWO_PI
    while z.lo >= FTWO_PI.hi:
        z = z - FTWO_PI
    if z.width() >= FTWO_PI.lo:
        return FIV(-1.0, 1.0)

    def cos_sc(t):
        q = round(t / 1.5707963267948966)
        d = FIV(t) - FIV(q) * FHALF_PI
        d2 = d.sqr()
        r = q % 4
        if r == 0 or r == 2:
            s = F1
            term = F1
            for j in range(1, 9):
                term = term * d2 * _COS_INV[j]
                s = s - term if (j & 1) else s + term
            rem = (FIV(max(abs(d.lo), abs(d.hi))).pow_int(18) * _INV_FACT[18]).hi
            if r == 0:
                return FIV(max(-1.0, NA(s.lo - rem, NINF)), min(1.0, NA(s.hi + rem, INF)))
            return FIV(max(-1.0, NA(-s.hi - rem, NINF)), min(1.0, NA(-s.lo + rem, INF)))
        s = d
        term = d
        for j in range(1, 9):
            term = term * d2 * _SIN_INV[j]
            s = s - term if (j & 1) else s + term
        rem = (FIV(max(abs(d.lo), abs(d.hi))).pow_int(19) * _INV_FACT[19]).hi
        if r == 3:
            return FIV(max(-1.0, NA(s.lo - rem, NINF)), min(1.0, NA(s.hi + rem, INF)))
        return FIV(max(-1.0, NA(-s.hi - rem, NINF)), min(1.0, NA(-s.lo + rem, INF)))

    c1 = cos_sc(z.lo)
    c2 = cos_sc(z.hi)
    lo = min(c1.lo, c2.lo)
    hi = max(c1.hi, c2.hi)
    for m in range(6):
        mpi = FIV(m) * FPI
        if not (z.hi < mpi.lo or z.lo > mpi.hi):
            if m % 2 == 0:
                hi = 1.0
            else:
                lo = -1.0
    return FIV(lo, hi)


# Self-test of transcendental enclosures against 34-digit directed Decimal
for _xs in ['0.0', '0.3', '1.0', '1.5']:
    _ed = DIV(_xs).exp()
    _ef = fiv_exp_pt(float(_xs))
    assert Decimal.from_float(_ef.lo) <= _ed.lo and Decimal.from_float(_ef.hi) >= _ed.hi
for _xs in ['0.1', '0.5', '1.0', '2.7', '10.0']:
    _ld = DIV(_xs).ln()
    _lf = fiv_ln_pt(float(_xs))
    assert Decimal.from_float(_lf.lo) <= _ld.lo and Decimal.from_float(_lf.hi) >= _ld.hi


# ==============================================================================
# 1. VALIDATED 2D LOHNER QR POLYTROPE ODE SOLVER
# ==============================================================================
class ValidatedPolytrope:
    def __init__(self, s_num, s_den, r0=0.02, h_base=0.04):
        self.s_num = s_num
        self.s_den = s_den
        self.s_is_zero = (s_num == 0)
        s_div = DIV.rat(s_num, s_den)
        p_div = (DIV(5) - s_div) * DIV.rat(1, 2)
        self.s = s_div.to_fiv()
        self.p = p_div.to_fiv()
        self.two_ms = (DIV(2) - s_div).to_fiv()
        self.three_ms = (DIV(3) - s_div).to_fiv()
        self.r0 = r0

        if self.s_is_zero:
            self.Cs = (DIV(15) / (DIV(16) * DIV(2).sqrt() * DPI)).to_fiv()
            self.c_B = F0
        else:
            g1 = div_gamma_pos(DIV(1) - s_div * DIV.rat(1, 2))
            g2 = div_gamma_pos(DIV.rat(3, 2) - s_div * DIV.rat(1, 2))
            two_p1 = ((p_div + DIV(1)) * DLN2).exp()
            Cs_d = DIV(1) / (two_p1 * DPI * DPI.sqrt()
                             / ((DIV(3) - s_div) * (DIV(5) - s_div)) * (g1 / g2))
            self.Cs = Cs_d.to_fiv()
            g3 = div_gamma_pos((DIV(1) - s_div) * DIV.rat(1, 2))
            two_q = (((DIV(2) - s_div) * DIV.rat(1, 2)) * DLN2).exp()
            self.c_B = (DIV(2) * DPI * s_div * Cs_d * two_q
                        * (DIV(2) / ((DIV(2) - s_div) * (DIV(4) - s_div)))
                        * DPI.sqrt() * (g3 / g1)).to_fiv()

        self.a1 = F1 / (self.two_ms * self.three_ms)
        self.a2 = self.p * self.a1 / ((FIV(4.0) - F2 * self.s) * (FIV(5.0) - F2 * self.s))
        self.c2_rho = self.p * self.a2 + self.p * (self.p - F1) * FHALF * self.a1.sqr()
        self.a3 = self.c2_rho / ((FIV(6.0) - FIV(3.0) * self.s) * (FIV(7.0) - FIV(3.0) * self.s))
        # Verify convexity hypothesis t = a1*u - a2*u^2 >= 0 on [0, r0]:
        assert (self.a2 * fiv_pow_pos(FIV(self.r0), self.two_ms)).hi < self.a1.lo

        psi0, M0 = self._eval_near_zero(FIV(r0))
        y_mid = [psi0.mid(), M0.mid()]
        rad0 = [max(NA(psi0.hi - y_mid[0], INF), NA(y_mid[0] - psi0.lo, INF)),
                max(NA(M0.hi - y_mid[1], INF), NA(y_mid[1] - M0.lo, INF))]
        B = [[FIV(rad0[0]), F0], [F0, FIV(rad0[1])]]
        self.steps = []
        rk = r0
        while True:
            r_psi = NA(max(abs(B[0][0].lo), abs(B[0][0].hi))
                       + max(abs(B[0][1].lo), abs(B[0][1].hi)), INF)
            r_M = NA(max(abs(B[1][0].lo), abs(B[1][0].hi))
                     + max(abs(B[1][1].lo), abs(B[1][1].hi)), INF)
            psi_k = FIV(NA(y_mid[0] - r_psi, NINF), NA(y_mid[0] + r_psi, INF))
            M_k = FIV(NA(y_mid[1] - r_M, NINF), NA(y_mid[1] + r_M, INF))

            use_o2 = (psi_k.lo < 0.05)
            h = min(h_base, rk * 0.2)
            if use_o2:
                h = min(h, 0.005)
                if psi_k.lo < 0.005:
                    h = min(h, 0.002)
                if psi_k.lo < 0.0005:
                    h = min(h, 0.0004)
            rk1 = rk + h
            h_iv = FIV(rk1) - FIV(rk)
            r_iv = FIV(rk, rk1)

            psi_hi_p = fiv_pow_pos(FIV(max(0.0, psi_k.hi)), self.p)
            dM_max = ((fiv_pow_pos(FIV(rk1), self.three_ms)
                       - fiv_pow_pos(FIV(rk), self.three_ms)) / self.three_ms * psi_hi_p).hi
            M_box = FIV(M_k.lo, NA(M_k.hi + dM_max, INF))
            dPsi_max = (FIV(M_box.hi) * (F1 / FIV(rk) - F1 / FIV(rk1))).hi
            psi_box = FIV(NA(psi_k.lo - dPsi_max, NINF), psi_k.hi)
            if psi_box.lo <= 0.0:
                self._finish_crossing(rk, psi_k, M_k)
                break

            order = 2 if use_o2 else 5
            cp_pt, cM_pt = self._taylor(FIV(rk), FIV(y_mid[0]), FIV(y_mid[1]), order)
            rp_rem, rM_rem = self._taylor_rem(r_iv, psi_box, M_box, order + 1)
            hp = [F1]
            for _ in range(order + 1):
                hp.append(hp[-1] * h_iv)
            psi_pt = sum((cp_pt[j] * hp[j] for j in range(order + 1)), F0) + rp_rem * hp[order + 1]
            M_pt = sum((cM_pt[j] * hp[j] for j in range(order + 1)), F0) + rM_rem * hp[order + 1]

            J = self._taylor_jac(FIV(rk), psi_k, M_k, h_iv, order)
            JB = [[J[i][0] * B[0][j] + J[i][1] * B[1][j] for j in range(2)] for i in range(2)]
            y_new = [psi_pt.mid(), M_pt.mid()]
            e_rad = [max(NA(psi_pt.hi - y_new[0], INF), NA(y_new[0] - psi_pt.lo, INF)),
                     max(NA(M_pt.hi - y_new[1], INF), NA(y_new[1] - M_pt.lo, INF))]
            B_hat = [[JB[i][j].mid() for j in range(2)] for i in range(2)]
            for i in range(2):
                for j in range(2):
                    d_ij = max(NA(JB[i][j].hi - B_hat[i][j], INF),
                               NA(B_hat[i][j] - JB[i][j].lo, INF))
                    e_rad[i] = NA(e_rad[i] + d_ij, INF)
            n0 = B_hat[0][0] ** 2 + B_hat[1][0] ** 2
            n1 = B_hat[0][1] ** 2 + B_hat[1][1] ** 2
            c0, c1 = (B_hat[0][0], B_hat[1][0]) if n0 >= n1 else (B_hat[0][1], B_hat[1][1])
            norm = math.sqrt(c0 * c0 + c1 * c1)
            if norm > 0.0:
                q00, q10 = c0 / norm, c1 / norm
                Q = [[FIV(q00), FIV(-q10)], [FIV(q10), FIV(q00)]]
            else:
                Q = [[F1, F0], [F0, F1]]
            detQ = Q[0][0] * Q[1][1] - Q[0][1] * Q[1][0]
            assert detQ.lo > 0.5
            Qinv = [[Q[1][1] / detQ, -Q[0][1] / detQ], [-Q[1][0] / detQ, Q[0][0] / detQ]]
            rho = [0.0, 0.0]
            for i in range(2):
                s_row = 0.0
                for j in range(2):
                    wij = Qinv[i][0] * FIV(B_hat[0][j]) + Qinv[i][1] * FIV(B_hat[1][j])
                    s_row = NA(s_row + max(abs(wij.lo), abs(wij.hi)), INF)
                for j in range(2):
                    s_row = NA(s_row + NA(max(abs(Qinv[i][j].lo), abs(Qinv[i][j].hi)) * e_rad[j], INF), INF)
                rho[i] = s_row
            B_new = [[Q[i][j] * FIV(rho[j]) for j in range(2)] for i in range(2)]
            rn_psi = NA(max(abs(B_new[0][0].lo), abs(B_new[0][0].hi))
                        + max(abs(B_new[0][1].lo), abs(B_new[0][1].hi)), INF)
            rn_M = NA(max(abs(B_new[1][0].lo), abs(B_new[1][0].hi))
                      + max(abs(B_new[1][1].lo), abs(B_new[1][1].hi)), INF)
            psi_next = FIV(NA(y_new[0] - rn_psi, NINF), NA(y_new[0] + rn_psi, INF))
            M_next = FIV(NA(y_new[1] - rn_M, NINF), NA(y_new[1] + rn_M, INF))
            self.steps.append((rk, rk1, psi_k, M_k, psi_next, M_next,
                               FIV(psi_next.lo, psi_k.hi), FIV(M_k.lo, M_next.hi)))
            rk = rk1
            y_mid = y_new
            B = B_new

        one_ms = F1 - self.s
        exp_b = (FIV(4.0) - self.s) * FHALF
        max_r2nu = (self.p * fiv_pow_pos(FIV(self.r0), self.two_ms)).hi
        max_r2beta = (self.c_B * fiv_pow_pos(FIV(self.r0), one_ms)).hi if not self.s_is_zero else 0.0
        for rk, rk1, psi_k, M_k, psi_k1, M_k1, pbox, Mbox in self.steps:
            r_iv = FIV(rk, rk1)
            vnu = self.p * fiv_pow_pos(r_iv, self.two_ms) * fiv_pow_pos(pbox, self.p - F1)
            if vnu.hi > max_r2nu:
                max_r2nu = vnu.hi
            if not self.s_is_zero:
                vb = self.c_B * fiv_pow_pos(r_iv, one_ms) * fiv_pow_pos(pbox, exp_b)
                if vb.hi > max_r2beta:
                    max_r2beta = vb.hi
        self.max_r2nu = max_r2nu
        self.max_r2beta = max_r2beta
        if not self.s_is_zero:
            assert max_r2nu < 6.0
            self.lam_up_elem = (FIV(0.75) * FIV(max_r2beta) / (FIV(6.0) - FIV(max_r2nu))).hi
        if self.s_is_zero:
            self._build_I4_table()

    def _eval_near_zero(self, r_iv):
        def psi_at(r_f):
            u = fiv_pow_pos(FIV(r_f), self.two_ms)
            u2 = u.sqr()
            u3 = u2 * u
            return FIV((F1 - self.a1 * u + self.a2 * u2 - self.a3 * u3).lo,
                       (F1 - self.a1 * u + self.a2 * u2).hi)

        def M_at(r_f):
            rv = FIV(r_f)
            u = fiv_pow_pos(rv, self.two_ms)
            r3ms = fiv_pow_pos(rv, self.three_ms)
            lo = (r3ms * (F1 / self.three_ms - self.p * self.a1 * u / (FIV(5.0) - F2 * self.s))).lo
            hi = (r3ms * (F1 / self.three_ms - self.p * self.a1 * u / (FIV(5.0) - F2 * self.s)
                          + self.c2_rho * u.sqr() / (FIV(7.0) - FIV(3.0) * self.s))).hi
            return FIV(lo, hi)

        return FIV(psi_at(r_iv.hi).lo, psi_at(r_iv.lo).hi), FIV(M_at(r_iv.lo).lo, M_at(r_iv.hi).hi)

    def _taylor(self, r, psi, M, order):
        p = self.p
        two_ms = self.two_ms
        cp = [psi] + [None] * order
        cM = [M] + [None] * order
        inv_r = F1 / r
        ir2 = [inv_r.sqr()]
        for k in range(1, order):
            ir2.append(ir2[-1] * (-inv_r) * FIV(k + 1) * _INV_INT[k])
        r2ms = [fiv_pow_pos(r, two_ms)]
        for k in range(1, order):
            r2ms.append(r2ms[-1] * inv_r * (two_ms - FIV(k - 1)) * _INV_INT[k])
        pp = [fiv_pow_pos(psi, p)] + [None] * (order - 1)
        for k in range(order):
            sp = F0
            sM = F0
            for j in range(k + 1):
                sp = sp + cM[j] * ir2[k - j]
                sM = sM + pp[j] * r2ms[k - j]
            cp[k + 1] = -sp * _INV_INT[k + 1]
            cM[k + 1] = sM * _INV_INT[k + 1]
            if k < order - 1:
                n = k + 1
                acc = F0
                for j in range(1, n + 1):
                    acc = acc + ((p + F1) * FIV(j) - FIV(n)) * cp[j] * pp[n - j]
                pp[n] = acc / (FIV(n) * cp[0])
        return cp, cM

    def _taylor_rem(self, r, psi, M, order):
        cp, cM = self._taylor(r, psi, M, order)
        return cp[order], cM[order]

    def _taylor_jac(self, r, psi, M, h, order):
        p = self.p
        two_ms = self.two_ms
        inv_r = F1 / r
        ir2 = [inv_r.sqr()]
        for k in range(1, order):
            ir2.append(ir2[-1] * (-inv_r) * FIV(k + 1) * _INV_INT[k])
        r2ms = [fiv_pow_pos(r, two_ms)]
        for k in range(1, order):
            r2ms.append(r2ms[-1] * inv_r * (two_ms - FIV(k - 1)) * _INV_INT[k])
        cp = [psi] + [None] * order
        cM = [M] + [None] * order
        pp = [fiv_pow_pos(psi, p)] + [None] * (order - 1)
        dcp = [[F1, F0]] + [[None, None] for _ in range(order)]
        dcM = [[F0, F1]] + [[None, None] for _ in range(order)]
        dpp = [[p * fiv_pow_pos(psi, p - F1), F0]] + [[None, None] for _ in range(order - 1)]
        for k in range(order):
            sp = F0
            sM = F0
            for j in range(k + 1):
                sp = sp + cM[j] * ir2[k - j]
                sM = sM + pp[j] * r2ms[k - j]
            cp[k + 1] = -sp * _INV_INT[k + 1]
            cM[k + 1] = sM * _INV_INT[k + 1]
            for col in range(2):
                dsp = F0
                dsM = F0
                for j in range(k + 1):
                    dsp = dsp + dcM[j][col] * ir2[k - j]
                    dsM = dsM + dpp[j][col] * r2ms[k - j]
                dcp[k + 1][col] = -dsp * _INV_INT[k + 1]
                dcM[k + 1][col] = dsM * _INV_INT[k + 1]
            if k < order - 1:
                n = k + 1
                acc = F0
                for j in range(1, n + 1):
                    acc = acc + ((p + F1) * FIV(j) - FIV(n)) * cp[j] * pp[n - j]
                pp[n] = acc / (FIV(n) * cp[0])
                for col in range(2):
                    dacc = F0
                    for j in range(1, n + 1):
                        coef = (p + F1) * FIV(j) - FIV(n)
                        dacc = dacc + coef * (dcp[j][col] * pp[n - j] + cp[j] * dpp[n - j][col])
                    dpp[n][col] = (dacc - FIV(n) * pp[n] * dcp[0][col]) / (FIV(n) * cp[0])
        hp = [F1]
        for _ in range(order):
            hp.append(hp[-1] * h)
        J = [[F0, F0], [F0, F0]]
        for col in range(2):
            for j in range(order + 1):
                J[0][col] = J[0][col] + dcp[j][col] * hp[j]
                J[1][col] = J[1][col] + dcM[j][col] * hp[j]
        return J

    def _finish_crossing(self, rk, psi_k, M_k):
        inv_R_hi = (F1 / FIV(rk) - FIV(psi_k.hi) / FIV(M_k.lo)).lo
        R_hi = NA(1.0 / inv_R_hi, INF)
        psi_hi_p = fiv_pow_pos(FIV(psi_k.hi), self.p)
        dM_max = ((fiv_pow_pos(FIV(R_hi), self.three_ms)
                   - fiv_pow_pos(FIV(rk), self.three_ms)) / self.three_ms * psi_hi_p).hi
        M_end = FIV(M_k.lo, NA(M_k.hi + dM_max, INF))
        inv_R_lo = (F1 / FIV(rk) - FIV(psi_k.lo) / FIV(M_end.hi)).hi
        R_lo = NA(1.0 / inv_R_lo, NINF)
        self.R = FIV(R_lo, R_hi)
        self.M_tot = M_end
        self.steps.append((rk, R_hi, psi_k, M_k, F0, M_end, FIV(0.0, psi_k.hi), M_end))

    def eval_Psi_M_pt(self, r_f):
        if r_f <= self.r0:
            return self._eval_near_zero(FIV(r_f))
        if r_f >= self.R.hi:
            return F0, self.M_tot
        lo, hi = 0, len(self.steps) - 1
        while lo < hi:
            mid = (lo + hi) >> 1
            if self.steps[mid][1] <= r_f:
                lo = mid + 1
            else:
                hi = mid
        rk, rk1, psi_k, M_k, psi_k1, M_k1, pbox, Mbox = self.steps[lo]
        if r_f == rk:
            return psi_k, M_k
        if r_f == rk1 and lo < len(self.steps) - 1:
            return psi_k1, M_k1
        inv_f = F1 / FIV(rk) - F1 / FIV(r_f)
        p_f = psi_k - Mbox * inv_f
        dM_int = (fiv_pow_pos(FIV(r_f), self.three_ms)
                  - fiv_pow_pos(FIV(rk), self.three_ms)) / self.three_ms
        M_f = M_k + dM_int * fiv_pow_pos(pbox, self.p)
        p_lo = max(0.0, p_f.lo, pbox.lo)
        p_hi = min(p_f.hi, pbox.hi)
        M_lo = max(M_f.lo, Mbox.lo)
        M_hi = min(M_f.hi, Mbox.hi)
        if lo < len(self.steps) - 1:
            inv_b = F1 / FIV(r_f) - F1 / FIV(rk1)
            p_b = psi_k1 + Mbox * inv_b
            dM_b = (fiv_pow_pos(FIV(rk1), self.three_ms)
                    - fiv_pow_pos(FIV(r_f), self.three_ms)) / self.three_ms
            M_b = M_k1 - dM_b * fiv_pow_pos(pbox, self.p)
            p_lo = max(p_lo, p_b.lo)
            p_hi = min(p_hi, p_b.hi)
            M_lo = max(M_lo, M_b.lo)
            M_hi = min(M_hi, M_b.hi)
        return FIV(p_lo, max(p_lo, p_hi)), FIV(M_lo, max(M_lo, M_hi))

    def eval_Psi_M(self, r_iv):
        if not isinstance(r_iv, FIV):
            r_iv = FIV(r_iv)
        p_lo_r, M_lo_r = self.eval_Psi_M_pt(r_iv.lo)
        p_hi_r, M_hi_r = self.eval_Psi_M_pt(r_iv.hi)
        return FIV(p_hi_r.lo, p_lo_r.hi), FIV(M_lo_r.lo, M_hi_r.hi)

    def eval_a_pt(self, r_f):
        if self.s_is_zero and r_f <= self.r0:
            r2 = FIV(r_f).sqr()
            lo = (_INV_INT[3] - self.p * self.a1 * r2 * _INV_INT[5]).lo
            hi = (_INV_INT[3] - self.p * self.a1 * r2 * _INV_INT[5]
                  + self.c2_rho * r2.sqr() * _INV_INT[7]).hi
            return FIV(lo, hi)
        _, M_pt = self.eval_Psi_M_pt(r_f)
        return M_pt / FIV(r_f).pow_int(3)

    def eval_a(self, r_iv):
        if not isinstance(r_iv, FIV):
            r_iv = FIV(r_iv)
        return FIV(self.eval_a_pt(r_iv.hi).lo, self.eval_a_pt(r_iv.lo).hi)

    def _build_I4_table(self):
        p_r0, _ = self.eval_Psi_M_pt(self.r0)
        g_r0_lo = (p_r0 * p_r0.sqrt() * self.eval_a_pt(self.r0)).lo
        I4_r0 = FIV(g_r0_lo, _INV_INT[3].hi) * FIV(self.r0).pow_int(5) * _INV_INT[5]
        self.I4_nodes = [0.0, self.r0]
        self.I4_vals = [F0, I4_r0]
        acc = I4_r0
        Nsub = 8
        for rk, rk1, psi_k, M_k, psi_k1, M_k1, pbox, Mbox in self.steps:
            for j in range(Nsub):
                ra = rk if j == 0 else rk + (rk1 - rk) * j / Nsub
                rb = rk1 if j == Nsub - 1 else rk + (rk1 - rk) * (j + 1) / Nsub
                pa = psi_k if j == 0 else self.eval_Psi_M_pt(ra)[0]
                pb = psi_k1 if j == Nsub - 1 else self.eval_Psi_M_pt(rb)[0]
                g_hi = (pa * pa.sqrt() * self.eval_a_pt(ra)).hi
                g_lo = (pb * pb.sqrt() * self.eval_a_pt(rb)).lo
                w5 = (FIV(rb).pow_int(5) - FIV(ra).pow_int(5)) * _INV_INT[5]
                acc = acc + w5 * FIV(g_lo, g_hi)
                self.I4_nodes.append(rb)
                self.I4_vals.append(acc)

    def eval_neg_hprime_pt(self, r_f):
        if r_f <= self.r0:
            p_r, _ = self.eval_Psi_M_pt(r_f)
            g_lo = (p_r * p_r.sqrt() * self.eval_a_pt(r_f)).lo
            return FIV((FIV(g_lo) * FIV(0.25)).lo, _INV_INT[12].hi)
        lo, hi = 1, len(self.I4_nodes) - 1
        while lo < hi:
            mid = (lo + hi) >> 1
            if self.I4_nodes[mid] <= r_f:
                lo = mid + 1
            else:
                hi = mid
        r_prev = self.I4_nodes[lo - 1]
        p_prev, _ = self.eval_Psi_M_pt(r_prev)
        p_cur, _ = self.eval_Psi_M_pt(r_f)
        g_hi = (p_prev * p_prev.sqrt() * self.eval_a_pt(r_prev)).hi
        g_lo = (p_cur * p_cur.sqrt() * self.eval_a_pt(r_f)).lo
        I4_cur = (self.I4_vals[lo - 1]
                  + (FIV(r_f).pow_int(5) - FIV(r_prev).pow_int(5)) * _INV_INT[5] * FIV(g_lo, g_hi))
        return FIV(1.25) * I4_cur / FIV(r_f).pow_int(5)

    def invert_Psi(self, psi_target_iv):
        def find_ge(val):
            if val >= 1.0:
                return 0.0
            if val <= 0.0:
                return self.R.lo
            lo, hi = 0.0, self.R.hi
            for _ in range(36):
                mid = 0.5 * (lo + hi)
                if self.eval_Psi_M_pt(mid)[0].hi >= val:
                    lo = mid
                else:
                    hi = mid
            return lo

        def find_le(val):
            if val >= 1.0:
                return 0.0
            if val <= 0.0:
                return self.R.hi
            lo, hi = 0.0, self.R.hi
            for _ in range(36):
                mid = 0.5 * (lo + hi)
                if self.eval_Psi_M_pt(mid)[0].lo <= val:
                    hi = mid
                else:
                    lo = mid
            return hi

        r_lo = find_ge(psi_target_iv.hi)
        r_hi = find_le(psi_target_iv.lo)
        return FIV(r_lo, max(r_lo, r_hi))


# ==============================================================================
# CHECK 1: VALIDATED 2D LOHNER QR ODE ENCLOSURES
# ==============================================================================
print("=== CHECK 1: Validated 2D Lohner QR ODE Enclosures ===")
polys = {}
for _name, _sn, _sd in [("s=0", 0, 1), ("s=2/3", 2, 3), ("s=1/3", 1, 3),
                        ("s=0.15", 3, 20), ("s=0.10", 1, 10), ("s=0.05", 1, 20)]:
    _pol = ValidatedPolytrope(_sn, _sd)
    polys[_name] = _pol
    _extra = f", lam_+^elem <= {_pol.lam_up_elem:.6f}" if not _pol.s_is_zero else ""
    print(f"  {_name:6s}: R_s in [{_pol.R.lo:.9f}, {_pol.R.hi:.9f}] (w={_pol.R.width():.2e}), "
          f"M in [{_pol.M_tot.lo:.8f}, {_pol.M_tot.hi:.8f}], max(r^2 nu)<={_pol.max_r2nu:.6f}{_extra}")
print()


# ==============================================================================
# CHECK 2: UNIQUENESS OF ell = 2 VIA Tr(N_4^{-1/2} S N_4^{-1/2})
# ==============================================================================
pol0 = polys["s=0"]


def eval_Q_A_s0_pt(A_f, y_f):
    if A_f == 0.0:
        return _INV_INT[3]
    r_lo = 0.0 if y_f == 0.0 else (FIV(A_f) * FIV(y_f).sqrt()).lo
    b_lo = pol0.eval_a_pt(A_f).lo
    b_hi = pol0.eval_a_pt(r_lo).hi
    if y_f <= 0.92 and A_f >= 0.12:
        p_y, _ = pol0.eval_Psi_M(FIV(A_f) * FIV(y_f).sqrt())
        p_A, _ = pol0.eval_Psi_M_pt(A_f)
        dd = F2 * (p_y - p_A) / (FIV(A_f).sqr() * (F1 - FIV(y_f)))
        b_lo = max(b_lo, dd.lo)
        b_hi = min(b_hi, dd.hi)
    elif y_f < 1.0:
        Nsub = 6
        s_lo, s_hi = 0.0, 0.0
        for j in range(Nsub):
            t0_iv = FIV(y_f) + (F1 - FIV(y_f)) * FIV(j) * _INV_INT[Nsub]
            t1_iv = F1 if j == Nsub - 1 else FIV(y_f) + (F1 - FIV(y_f)) * FIV(j + 1) * _INV_INT[Nsub]
            r_hi_j = min(A_f, (FIV(A_f) * t1_iv.sqrt()).hi)
            r_lo_j = max(0.0, (FIV(A_f) * t0_iv.sqrt()).lo)
            s_lo = NA(s_lo + pol0.eval_a_pt(r_hi_j).lo, NINF)
            s_hi = NA(s_hi + pol0.eval_a_pt(r_lo_j).hi, INF)
        b_lo = max(b_lo, (FIV(s_lo) * _INV_INT[Nsub]).lo)
        b_hi = min(b_hi, (FIV(s_hi) * _INV_INT[Nsub]).hi)
    return FIV(b_lo, max(b_lo, b_hi))


def eval_Q_A_s0(A_iv, y_iv):
    return FIV(eval_Q_A_s0_pt(A_iv.hi, y_iv.hi).lo, eval_Q_A_s0_pt(A_iv.lo, y_iv.lo).hi)


def precompute_W_Ky_pt(N_u, Ns):
    # Exact equal-width partition u_k^* = k*(pi/2)/N_u enclosed strictly by u_k_iv!
    y_pts = [F0] + [fiv_sin_0_pi2(FHALF_PI * FIV(k) * _INV_INT[N_u]).sqr() for k in range(1, N_u)] + [F1]
    s_nd = [(j * j) / float(Ns * Ns) for j in range(Ns + 1)]

    def int_Ky(y_f, s0, s1):
        ds = FIV(s1) - FIV(s0)
        sm = (FIV(s0) + FIV(s1)) * FHALF
        if y_f <= s0:
            return F0 if y_f >= 1.0 else ds * (F1 - sm) / (F1 - FIV(y_f))
        if y_f >= s1:
            return F0 if y_f <= 0.0 else ds * sm / FIV(y_f)
        p1 = (FIV(y_f) - FIV(s0)) * (FIV(s0) + FIV(y_f)) * FHALF / FIV(y_f)
        p2 = (FIV(s1) - FIV(y_f)) * (F2 - FIV(y_f) - FIV(s1)) * FHALF / (F1 - FIV(y_f))
        return p1 + p2

    W = []
    for k in range(N_u + 1):
        y_iv = y_pts[k]
        row = []
        for js in range(Ns):
            s0, s1 = s_nd[js], s_nd[js + 1]
            v0 = int_Ky(y_iv.lo, s0, s1)
            v1 = int_Ky(y_iv.hi, s0, s1)
            w_lo = min(v0.lo, v1.lo)
            w_hi = max(v0.hi, v1.hi)
            if not (y_iv.hi <= s0 or y_iv.lo >= s1):
                w_hi = max(w_hi, (FIV(s1) - FIV(s0)).hi)
            row.append(FIV(w_lo, w_hi))
        W.append(row)
    return y_pts, W


N_u_c0 = 200
Ns_c0 = 24
_Y_PTS_C0, _W_KY_C0 = precompute_W_Ky_pt(N_u_c0, Ns_c0)


def eval_c0_s0_iv(A_iv):
    # Exact monotonicity: both Q_A(y) and R(A, y) = (Q_A(0)-Q_A(y))/(A^2 y) are strictly decreasing in A and y.
    A0, A1 = A_iv.lo, A_iv.hi
    Q0_A0 = eval_Q_A_s0_pt(A0, 0.0)
    Q0_A1 = eval_Q_A_s0_pt(A1, 0.0)
    Q0_iv = FIV(Q0_A1.lo, Q0_A0.hi)
    sqQ0 = Q0_iv.sqrt()
    hp_lo = []
    hp_hi = []
    for js in range(Ns_c0):
        r0_0 = 0.0 if js == 0 else max(0.0, (FIV(A0) * FIV(js) * _INV_INT[Ns_c0]).lo)
        r1_1 = min(pol0.R.hi, (FIV(A1) * FIV(js + 1) * _INV_INT[Ns_c0]).hi)
        hp_hi.append(pol0.eval_neg_hprime_pt(r0_0).hi)
        hp_lo.append(pol0.eval_neg_hprime_pt(r1_1).lo)
    A0_sq = FIV(A0).sqr()
    A1_sq = FIV(A1).sqr()
    Q_lo_arr = []
    Q_hi_arr = []
    R_lo_arr = []
    R_hi_arr = []
    for k in range(N_u_c0 + 1):
        yk = _Y_PTS_C0[k]
        qk_A0 = eval_Q_A_s0_pt(A0, yk.lo)
        qk_A1 = eval_Q_A_s0_pt(A1, yk.hi)
        Q_lo_arr.append(qk_A1.lo)
        Q_hi_arr.append(qk_A0.hi)
        if A0 >= 1.5 and yk.lo >= 0.15:
            dd1 = (Q0_A1 - qk_A1) / (A1_sq * yk)
            dd0 = (Q0_A0 - qk_A0) / (A0_sq * yk)
            r_lo_s = max(0.0, dd1.lo)
            r_hi_s = max(r_lo_s, dd0.hi)
        else:
            row = _W_KY_C0[k]
            r_lo_s = 0.0
            r_hi_s = 0.0
            for js in range(Ns_c0):
                r_lo_s = NA(r_lo_s + NA(hp_lo[js] * row[js].lo, NINF), NINF)
                r_hi_s = NA(r_hi_s + NA(hp_hi[js] * row[js].hi, INF), INF)
            if A1 >= 0.3 and yk.lo >= 0.015:
                dd1 = (Q0_A1 - qk_A1) / (A1_sq * yk)
                if dd1.lo <= r_hi_s:
                    r_lo_s = max(r_lo_s, dd1.lo)
            if A0 >= 0.3 and yk.lo >= 0.015:
                dd0 = (Q0_A0 - qk_A0) / (A0_sq * yk)
                if dd0.hi >= r_lo_s:
                    r_hi_s = min(r_hi_s, dd0.hi)
        R_lo_arr.append(r_lo_s)
        R_hi_arr.append(max(r_lo_s, r_hi_s))
    du = FHALF_PI * _INV_INT[N_u_c0]
    total = F0
    for k in range(N_u_c0):
        Qy = FIV(Q_lo_arr[k + 1], max(Q_lo_arr[k + 1], Q_hi_arr[k]))
        sqQy = Qy.sqrt()
        Rk = FIV(R_lo_arr[k + 1], max(R_lo_arr[k + 1], R_hi_arr[k]))
        total = total + du * Rk / (sqQ0 * sqQy * (sqQ0 + sqQy))
    return total


print("=== CHECK 2: Uniqueness of ell = 2 (Tr(N_4^{-1/2} S N_4^{-1/2})) ===")
N_c0 = 240
c0_nodes = [pol0.R.hi * k / N_c0 for k in range(N_c0)] + [pol0.R.hi]
c0_table = [eval_c0_s0_iv(FIV(c0_nodes[k], c0_nodes[k + 1])) for k in range(N_c0)]


def lookup_c0(A_iv):
    i0 = min(N_c0 - 1, max(0, int(A_iv.lo * N_c0 / pol0.R.hi)))
    i1 = min(N_c0 - 1, max(0, int(A_iv.hi * N_c0 / pol0.R.hi)))
    while i0 > 0 and c0_nodes[i0] > A_iv.lo:
        i0 -= 1
    while i1 < N_c0 - 1 and c0_nodes[i1 + 1] < A_iv.hi:
        i1 += 1
    return FIV(min(c0_table[k].lo for k in range(i0, i1 + 1)),
               max(c0_table[k].hi for k in range(i0, i1 + 1)))


N_u2 = 48
du2 = FHALF_PI * _INV_INT[N_u2]
u2_iv = [F0] + [FHALF_PI * FIV(k) * _INV_INT[N_u2] for k in range(1, N_u2)] + [FHALF_PI]
sin_pt = [F0] + [fiv_sin_0_pi2(u2_iv[k]) for k in range(1, N_u2)] + [F1]
cos_pt = [F1] + [fiv_cos_0_pi2(u2_iv[k]) for k in range(1, N_u2)] + [F0]
sin_u2 = [FIV(sin_pt[k].lo, sin_pt[k + 1].hi) for k in range(N_u2)]

Tr4_hi = 0.0
for iA in range(N_c0):
    A0, A1 = c0_nodes[iA], c0_nodes[iA + 1]
    A_iv = FIV(A0, A1)
    dA = FIV(A1) - FIV(A0)
    psi_A, _ = pol0.eval_Psi_M(A_iv)
    a_A = pol0.eval_a(A_iv)
    c0_A = c0_table[iA]
    inv_sqQ = [F1 / eval_Q_A_s0(A_iv, sin_u2[k].sqr()).sqrt() for k in range(N_u2)]
    J4_hi = 0.0
    cum_I_hi = 0.0
    for k in range(N_u2):
        if k == 0:
            part2 = (du2 * inv_sqQ[0].sqr() * _INV_INT[5] / cos_pt[1]).hi
            J4_hi = NA(J4_hi + part2, INF)
            cum_I_hi = NA(cum_I_hi + (inv_sqQ[0] * (sin_pt[1].pow_int(5) * _INV_INT[5] / cos_pt[1])).hi, INF)
        else:
            p2_quad = (FHALF * du2.sqr() * inv_sqQ[k].sqr()
                       * sin_pt[k + 1].pow_int(4) / sin_pt[k].pow_int(5)).hi
            if k < N_u2 - 6:
                int_inv_s5 = min((du2 / sin_pt[k].pow_int(5)).hi,
                                 ((F1 / sin_pt[k].pow_int(4) - F1 / sin_pt[k + 1].pow_int(4))
                                  * FIV(0.25) / cos_pt[k + 1]).hi)
                part2 = min(p2_quad, (du2 * inv_sqQ[k].sqr() * _INV_INT[5] / cos_pt[k + 1]).hi)
                dI_hi = min((du2 * inv_sqQ[k] * sin_pt[k + 1].pow_int(4)).hi,
                            (inv_sqQ[k] * ((sin_pt[k + 1].pow_int(5) - sin_pt[k].pow_int(5))
                                           * _INV_INT[5] / cos_pt[k + 1])).hi)
            else:
                int_inv_s5 = (du2 / sin_pt[k].pow_int(5)).hi
                part2 = p2_quad
                dI_hi = (du2 * inv_sqQ[k] * sin_pt[k + 1].pow_int(4)).hi
            part1 = (inv_sqQ[k] * FIV(cum_I_hi) * FIV(int_inv_s5)).hi
            J4_hi = NA(J4_hi + NA(part1 + part2, INF), INF)
            cum_I_hi = NA(cum_I_hi + dI_hi, INF)
    wt = (FIV(4.0) * FPI * pol0.Cs * FIV.rat(2, 9) * dA * psi_A * a_A / c0_A * FIV(J4_hi)).hi
    Tr4_hi = NA(Tr4_hi + wt, INF)

MP_hi = pol0.max_r2nu
Lam4_hi = (FIV.rat(55, 64) * FIV(Tr4_hi) / (F1 - FIV(MP_hi) * _INV_INT[20])).hi
Lam6plus_hi = (FIV.rat(9, 13) * FIV(Tr4_hi) / (F1 - FIV(MP_hi) * _INV_INT[42])).hi
print(f"  c_0([0, R0/{N_c0}]) = {c0_table[0]}, c_0([{N_c0-1}/{N_c0} R0, R0]) = {c0_table[-1]}")
print(f"  Rigorous M_P <= {MP_hi:.6f}")
print(f"  Rigorous Tr(N_4^(-1/2) S N_4^(-1/2)) <= {Tr4_hi:.6f}")
print(f"  Rigorous Lambda_4 <= {Lam4_hi:.6f}, Lambda_{{>=6}} <= {Lam6plus_hi:.6f}")
print()


# ==============================================================================
# CHECK 3: TWO-SIDED ENCLOSURES OF Lambda_2, c_*, Lambda_2^slow, c_*^slow
# ==============================================================================
print("=== CHECK 3: Certified Two-Sided Enclosures of Lambda_2, c_*, and Slow-Mode Comparison ===")

R_REF = FIV.rat(535527546, 100000000)
QTILDE_FULL = [FIV.rat(int(round(v * 1000000)), 1000000) for v in
               [5.660297, -2.090318, -1.848169, 0.383359, 0.292187, -0.196576,
                0.027643, 0.021151, -0.012694, 0.00215, 0.000782]]
QTILDE_SLOW = [FIV.rat(int(round(v * 1000000)), 1000000) for v in
               [3.742323, -1.990308, 0.427366, 0.034824, -0.076604, 0.043122,
                -0.017531, 0.005789, -0.001618, 0.000372, -9.6e-05]]


def cheb_to_power(coeffs):
    n = len(coeffs)
    T = [[F1], [F0, F1]]
    for j in range(1, n - 1):
        prev2 = T[-2]
        prev1 = T[-1]
        cur = [F0] * (len(prev1) + 1)
        for k, v in enumerate(prev1):
            cur[k + 1] = cur[k + 1] + F2 * v
        for k, v in enumerate(prev2):
            cur[k] = cur[k] - v
        T.append(cur)
    p = [F0] * n
    for j in range(n):
        for k, v in enumerate(T[j]):
            p[k] = p[k] + coeffs[j] * v
    return p


PWR_FULL = cheb_to_power(QTILDE_FULL)
PWR_SLOW = cheb_to_power(QTILDE_SLOW)


def eval_power_poly(pwr, r_iv):
    z = F2 * (r_iv / R_REF) - F1
    zm = FIV(z.mid())
    dz = FIV(NA(z.lo - zm.lo, NINF), NA(z.hi - zm.lo, INF))
    n = len(pwr)
    if dz.lo == 0.0 and dz.hi == 0.0:
        res = pwr[-1]
        for k in range(n - 2, -1, -1):
            res = res * zm + pwr[k]
        return res
    c = list(pwr)
    shifted = []
    for m in range(n):
        for k in range(n - 2, m - 1, -1):
            c[k] = c[k] + c[k + 1] * zm
        shifted.append(c[m])
    res = shifted[-1]
    for m in range(n - 2, -1, -1):
        res = res * dz + shifted[m]
    return res


def eval_u_picard_table(pwr_coeffs, Nr_u=576):
    nodes = [pol0.R.hi * k / Nr_u for k in range(Nr_u)] + [pol0.R.hi]
    rho_panel = []
    for k in range(Nr_u):
        r_iv = FIV(nodes[k], nodes[k + 1])
        psi_iv, _ = pol0.eval_Psi_M(r_iv)
        rho_panel.append(psi_iv * psi_iv.sqrt() * eval_power_poly(pwr_coeffs, r_iv))
    I_in = [F0]
    for k in range(Nr_u):
        w = (FIV(nodes[k + 1]).pow_int(3) - FIV(nodes[k]).pow_int(3)) * _INV_INT[3]
        I_in.append(I_in[-1] + w * rho_panel[k])
    I_out = [None] * (Nr_u + 1)
    I_out[Nr_u] = F0
    for k in range(Nr_u - 1, 0, -1):
        w = (F1 / FIV(nodes[k]).sqr() - F1 / FIV(nodes[k + 1]).sqr()) * FHALF
        I_out[k] = I_out[k + 1] + w * rho_panel[k]
    u_nodes = [eval_power_poly(pwr_coeffs, F0) * _INV_INT[6]]
    for k in range(1, Nr_u + 1):
        rk = FIV(nodes[k])
        u_nodes.append(_INV_INT[5] * (I_in[k] / rk.pow_int(3) + rk.sqr() * I_out[k]))
    p0_a = FHALF * rho_panel[0]
    p0_b = FIV(nodes[1]).sqr() * I_out[1]
    u_panel = [_INV_INT[5] * (_INV_INT[3] * rho_panel[0] + p0_a.hull(p0_b))]
    for k in range(1, Nr_u):
        r0_k, r1_k = FIV(nodes[k]), FIV(nodes[k + 1])
        r_iv = FIV(nodes[k], nodes[k + 1])
        A_in = I_in[k] / r0_k.pow_int(3)
        B_in = rho_panel[k] * _INV_INT[3]
        th1 = FIV((r0_k / r1_k).pow_int(3).lo, 1.0)
        part_in = A_in + (B_in - A_in) * (F1 - th1)
        C_out = r1_k.sqr() * I_out[k + 1]
        D_out = rho_panel[k] * FHALF
        th2 = FIV((r0_k / r1_k).sqr().lo, 1.0)
        part_out = C_out + (D_out - C_out) * (F1 - th2)
        u_cvx = _INV_INT[5] * (part_in + part_out)
        Iin_iv = FIV(I_in[k].lo, I_in[k + 1].hi)
        Iout_iv = FIV(I_out[k + 1].lo, I_out[k].hi)
        du_iv = _INV_INT[5] * (FIV(-3.0) * Iin_iv / r_iv.pow_int(4) + F2 * r_iv * Iout_iv)
        if du_iv.hi <= 0.0:
            u_mon = FIV(u_nodes[k + 1].lo, u_nodes[k].hi)
            u_panel.append(FIV(max(u_cvx.lo, u_mon.lo), min(u_cvx.hi, u_mon.hi)))
        else:
            u_panel.append(u_cvx)
    return nodes, u_nodes, u_panel


def lookup_u(u_nodes, u_panel, r_iv):
    N = len(u_panel)
    Rhi = u_nodes[-1]
    i0 = min(N - 1, max(0, int(r_iv.lo * N / Rhi)))
    i1 = min(N - 1, max(0, int(r_iv.hi * N / Rhi)))
    while i0 > 0 and u_nodes[i0] > r_iv.lo:
        i0 -= 1
    while i1 < N - 1 and u_nodes[i1 + 1] < r_iv.hi:
        i1 += 1
    return FIV(min(u_panel[k].lo for k in range(i0, i1 + 1)),
               max(u_panel[k].hi for k in range(i0, i1 + 1)))


def precompute_Iu_table(u_grid, u_panel, N_A=320, N_u=220):
    A_nodes = [pol0.R.hi * k / N_A for k in range(N_A)] + [pol0.R.hi]
    du = FHALF_PI * _INV_INT[N_u]
    su_pt = [F0] + [fiv_sin_0_pi2(FHALF_PI * FIV(k) * _INV_INT[N_u]) for k in range(1, N_u)] + [F1]
    Iu_panel = []
    for iA in range(N_A):
        A0, A1 = A_nodes[iA], A_nodes[iA + 1]
        Q_lo_arr = [eval_Q_A_s0_pt(A1, su_pt[k].sqr().hi).lo for k in range(N_u + 1)]
        Q_hi_arr = [eval_Q_A_s0_pt(A0, su_pt[k].sqr().lo).hi for k in range(N_u + 1)]
        acc = F0
        for ku in range(N_u):
            r_iv = FIV(NA(A0 * su_pt[ku].lo, NINF), min(pol0.R.hi, NA(A1 * su_pt[ku + 1].hi, INF)))
            u_iv = lookup_u(u_grid, u_panel, r_iv)
            Q_iv = FIV(Q_lo_arr[ku + 1], max(Q_lo_arr[ku + 1], Q_hi_arr[ku]))
            acc = acc + du * u_iv / Q_iv.sqrt()
        Iu_panel.append(acc)
    return A_nodes, Iu_panel


def eval_Su_over_psi32(r_iv, Iu_nodes, Iu_panel, N_th=80):
    psi_r, _ = pol0.eval_Psi_M(r_iv)
    c_fac = FIV(4.0) * F2.sqrt() * FPI * pol0.Cs
    N_Iu = len(Iu_panel)
    Rhi = Iu_nodes[-1]
    acc = F0
    s_pts = [F0] + [fiv_sin_0_pi2(FHALF_PI * FIV(k) * _INV_INT[N_th]) for k in range(1, N_th)] + [F1]
    c_pts = [F1] + [fiv_cos_0_pi2(FHALF_PI * FIV(k) * _INV_INT[N_th]) for k in range(1, N_th)] + [F0]
    ant = [s - s.pow_int(3) * _INV_INT[3] for s in s_pts]
    for k in range(N_th):
        w_k = ant[k + 1] - ant[k]
        ct2_iv = FIV(c_pts[k + 1].sqr().lo, c_pts[k].sqr().hi)
        A_iv = pol0.invert_Psi(psi_r * ct2_iv)
        A_iv = FIV(max(A_iv.lo, r_iv.lo), max(A_iv.lo, r_iv.lo, A_iv.hi))
        c0_A = lookup_c0(A_iv)
        i0 = min(N_Iu - 1, max(0, int(A_iv.lo * N_Iu / Rhi)))
        i1 = min(N_Iu - 1, max(0, int(A_iv.hi * N_Iu / Rhi)))
        while i0 > 0 and Iu_nodes[i0] > A_iv.lo:
            i0 -= 1
        while i1 < N_Iu - 1 and Iu_nodes[i1 + 1] < A_iv.hi:
            i1 += 1
        Iu_A = FIV(min(Iu_panel[m].lo for m in range(i0, i1 + 1)),
                   max(Iu_panel[m].hi for m in range(i0, i1 + 1)))
        acc = acc + w_k * Iu_A / c0_A
    return c_fac * acc


def eval_Phi_prime_w_s0(A_iv, w0, w1):
    w_iv = FIV(w0, w1)
    t_iv = w_iv.sqr()
    term1 = t_iv * pol0.eval_a(A_iv * w_iv)
    lo_v = 0.0
    hi_v = INF
    if w1 <= 0.72:
        qw = FIV(eval_Q_A_s0_pt(A_iv.hi, t_iv.hi).lo, eval_Q_A_s0_pt(A_iv.lo, t_iv.lo).hi)
        cf = (qw - term1) / (F1 - t_iv)
        lo_v = max(lo_v, cf.lo)
        hi_v = min(hi_v, cf.hi)
    if w0 >= 0.35 or lo_v <= 0.0:
        Neta = 12
        term2 = F0
        deta = _INV_INT[Neta]
        for j in range(Neta):
            eta = FIV((FIV(j) * deta).lo, 1.0 if j == Neta - 1 else (FIV(j + 1) * deta).hi)
            v_iv = w_iv + (F1 - w_iv) * eta
            v_iv = FIV(max(0.0, v_iv.lo), min(1.0, v_iv.hi))
            psi_v, _ = pol0.eval_Psi_M(A_iv * v_iv)
            rho_v = psi_v * psi_v * psi_v.sqrt()
            term2 = term2 + deta * rho_v * v_iv * (F1 - eta)
        pos_iv = (term1 + F2 * term2) / (F1 + w_iv).sqr()
        lo_v = max(lo_v, pos_iv.lo)
        hi_v = min(hi_v, pos_iv.hi)
    return FIV(lo_v, max(lo_v, hi_v))


def find_tp_from_r(r_iv, E_iv, L2_iv, rE_iv):
    def z2_max(t):
        return (F2 * FIV(t).sqr() * (pol0.eval_Psi_M_pt(t)[0] + FIV(E_iv.hi))).hi

    def z2_min(t):
        return (F2 * FIV(t).sqr() * (pol0.eval_Psi_M_pt(t)[0] + FIV(E_iv.lo))).lo

    lo, hi = 0.0, r_iv.lo
    for _ in range(14):
        m = 0.5 * (lo + hi)
        if z2_max(m) <= L2_iv.lo:
            lo = m
        else:
            hi = m
    rm_lo = lo
    lo, hi = rm_lo, r_iv.hi
    for _ in range(14):
        m = 0.5 * (lo + hi)
        if z2_min(m) >= L2_iv.hi:
            hi = m
        else:
            lo = m
    rm_hi = hi
    lo, hi = r_iv.lo, rE_iv.hi
    for _ in range(14):
        m = 0.5 * (lo + hi)
        if z2_min(m) >= L2_iv.hi:
            lo = m
        else:
            hi = m
    rp_lo = lo
    lo, hi = max(r_iv.lo, rp_lo), rE_iv.hi
    for _ in range(14):
        m = 0.5 * (lo + hi)
        if z2_max(m) <= L2_iv.lo:
            hi = m
        else:
            lo = m
    return FIV(rm_lo, max(rm_lo, rm_hi)), FIV(rp_lo, max(rp_lo, hi))


def eval_G_from_phi_table(t_grid, phi_lo, phi_hi, M_phi, b_iv, y_iv):
    def idx_of(t):
        i = min(M_phi - 1, max(0, int(math.sqrt(max(0.0, t)) * M_phi)))
        while i > 0 and t_grid[i] > t:
            i -= 1
        while i < M_phi - 1 and t_grid[i + 1] <= t:
            i += 1
        return i

    def range_bounds(t0, t1):
        i0 = idx_of(t0)
        i1 = idx_of(t1)
        while i1 < M_phi - 1 and t_grid[i1 + 1] < t1:
            i1 += 1
        return min(phi_lo[k] for k in range(i0, i1 + 1)), max(phi_hi[k] for k in range(i0, i1 + 1))

    b0, b1 = b_iv.lo, b_iv.hi
    y0, y1 = y_iv.lo, y_iv.hi
    if y0 <= b1 + 1e-12:
        lo_v, hi_v = range_bounds(b0, y1)
        return FIV(lo_v, hi_v)
    L_mid = FIV(y0) - FIV(b1)
    i_start = idx_of(b1)
    i_end = idx_of(y0)
    while i_end < M_phi - 1 and t_grid[i_end + 1] < y0:
        i_end += 1
    I_lo = 0.0
    I_hi = 0.0
    for k in range(i_start, i_end + 1):
        a_k = max(b1, t_grid[k])
        c_k = min(y0, t_grid[k + 1])
        if c_k > a_k:
            dk = FIV(c_k) - FIV(a_k)
            I_lo = NA(I_lo + (dk * FIV(phi_lo[k])).lo, NINF)
            I_hi = NA(I_hi + (dk * FIV(phi_hi[k])).hi, INF)
    v1_lo, v1_hi = range_bounds(b0, b1)
    v3_lo, v3_hi = range_bounds(y0, y1)
    W1 = (FIV(b1) - FIV(b0)).hi
    W3 = (FIV(y1) - FIV(y0)).hi
    g_lo = INF
    g_hi = NINF
    for w1 in (0.0, W1):
        for w3 in (0.0, W3):
            den_iv = L_mid + FIV(w1) + FIV(w3)
            num_lo_iv = FIV(I_lo) + FIV(w1) * FIV(v1_lo) + FIV(w3) * FIV(v3_lo)
            num_hi_iv = FIV(I_hi) + FIV(w1) * FIV(v1_hi) + FIV(w3) * FIV(v3_hi)
            g_lo = min(g_lo, (num_lo_iv / den_iv).lo)
            g_hi = max(g_hi, (num_hi_iv / den_iv).hi)
    return FIV(g_lo, max(g_lo, g_hi))


def exact_weighted_avg(u_lo, u_hi, w_lo, w_hi):
    """Exact zero-wrapping enclosure of (sum u_j w_j) / (sum w_j) over u_j in [u_lo, u_hi], w_j > 0."""
    n = len(u_lo)
    assert all(w > 0.0 for w in w_lo)
    den0 = 0.0
    num_lo0 = 0.0
    num_hi0 = 0.0
    for j in range(n):
        wm = 0.5 * (w_lo[j] + w_hi[j])
        den0 += wm
        num_lo0 += u_lo[j] * wm
        num_hi0 += u_hi[j] * wm
    m = num_lo0 / den0
    for _ in range(4):
        num_lo = 0.0
        den_hi = 0.0
        for j in range(n):
            wj = w_hi[j] if u_lo[j] < m else w_lo[j]
            num_lo = NA(num_lo + NA(u_lo[j] * wj, NINF), NINF)
            den_hi = NA(den_hi + wj, INF)
        m_new = (FIV(num_lo) / FIV(den_hi)).lo
        if m_new == m:
            break
        m = m_new
    while True:
        s_lo = 0.0
        d_hi = 0.0
        for j in range(n):
            diff_lo = (FIV(u_lo[j]) - FIV(m)).lo
            wj = w_hi[j] if diff_lo < 0.0 else w_lo[j]
            s_lo = NA(s_lo + NA(diff_lo * wj, NINF), NINF)
            d_hi = NA(d_hi + wj, INF)
        if s_lo >= 0.0:
            break
        m = min(NA(m, NINF), NA(m + NA(s_lo / d_hi, NINF), NINF))
    m_lo = m

    m = num_hi0 / den0
    for _ in range(4):
        num_hi = 0.0
        den_lo = 0.0
        for j in range(n):
            wj = w_hi[j] if u_hi[j] > m else w_lo[j]
            num_hi = NA(num_hi + NA(u_hi[j] * wj, INF), INF)
            den_lo = NA(den_lo + wj, NINF)
        m_new = (FIV(num_hi) / FIV(den_lo)).hi
        if m_new == m:
            break
        m = m_new
    while True:
        s_hi = 0.0
        d_lo = 0.0
        for j in range(n):
            diff_hi = (FIV(u_hi[j]) - FIV(m)).hi
            wj = w_hi[j] if diff_hi > 0.0 else w_lo[j]
            s_hi = NA(s_hi + NA(diff_hi * wj, INF), INF)
            d_lo = NA(d_lo + wj, NINF)
        if s_hi <= 0.0:
            break
        m = max(NA(m, INF), NA(m + NA(s_hi / d_lo, INF), INF))
    return FIV(m_lo, max(m_lo, m))


def precompute_ubar_table(u_grid, u_panel, N_A=64, N_h=48, N_orb=48, M_phi=24):
    t_grid = [(k * k) / float(M_phi * M_phi) for k in range(M_phi + 1)]
    M_q = 128
    q_grid = [(m * m) / float(M_q * M_q) for m in range(M_q + 1)]
    A_nodes = [pol0.R.hi * k / N_A for k in range(N_A)] + [pol0.R.hi]
    h_nodes = [k / N_h for k in range(N_h + 1)]
    # Exact equal-width partition [j*pi/(2*N_orb), (j+1)*pi/(2*N_orb)] enclosed by s2_orb[j]
    s_orb_pt = [F0] + [fiv_sin_0_pi2(FHALF_PI * FIV(j) * _INV_INT[N_orb]) for j in range(1, N_orb)] + [F1]
    s2_orb = [FIV(s_orb_pt[j].lo, s_orb_pt[j + 1].hi).sqr() for j in range(N_orb)]

    def lookup_Q_1d(q_lo_t, q_hi_t, y_iv):
        m0 = min(M_q, max(0, int(math.sqrt(max(0.0, y_iv.lo)) * M_q)))
        while m0 > 0 and q_grid[m0] > y_iv.lo:
            m0 -= 1
        m1 = min(M_q, max(0, int(math.sqrt(min(1.0, y_iv.hi)) * M_q) + 1))
        while m1 < M_q and q_grid[m1] < y_iv.hi:
            m1 += 1
        while m1 > 0 and q_grid[m1 - 1] >= y_iv.hi:
            m1 -= 1
        return FIV(q_lo_t[m1], max(q_lo_t[m1], q_hi_t[m0]))

    tbl = []
    for iA in range(N_A):
        A0, A1 = A_nodes[iA], A_nodes[iA + 1]
        A_iv = FIV(A0, A1)
        row = []
        phi_lo = []
        phi_hi = []
        for k in range(M_phi):
            p_iv = eval_Phi_prime_w_s0(A_iv, FIV(t_grid[k]).sqrt().lo, FIV(t_grid[k + 1]).sqrt().hi)
            phi_lo.append(p_iv.lo)
            phi_hi.append(p_iv.hi)
        q_lo_t = [eval_Q_A_s0_pt(A1, q_grid[m]).lo for m in range(M_q + 1)]
        q_hi_t = [eval_Q_A_s0_pt(A0, q_grid[m]).hi for m in range(M_q + 1)]
        for ih in range(N_h):
            h_iv = FIV(h_nodes[ih], h_nodes[ih + 1])
            b_iv = h_iv.sqr()
            r_box = FIV(NA(A_iv.lo * h_iv.lo, NINF), min(pol0.R.hi, A_iv.hi))
            u_triv = lookup_u(u_grid, u_panel, r_box)
            if iA == 0:
                row.append(u_triv)
                continue
            Qb = lookup_Q_1d(q_lo_t, q_hi_t, b_iv)
            u_lo_l = []
            u_hi_l = []
            w_lo_l = []
            w_hi_l = []
            for jo in range(N_orb):
                y_iv = b_iv + (F1 - b_iv) * s2_orb[jo]
                if y_iv.lo > 1.6 * b_iv.hi:
                    Qy = lookup_Q_1d(q_lo_t, q_hi_t, y_iv)
                    if b_iv.hi == 0.0:
                        G_iv = Qy
                    elif b_iv.lo == 0.0:
                        G_iv = Qy - (Qb - Qy) * FIV(0.0, (b_iv / (y_iv - b_iv)).hi)
                    else:
                        G_iv = Qy - (Qb - Qy) / (y_iv / b_iv - F1)
                    if y_iv.lo <= 3.0 * b_iv.hi or G_iv.lo <= 0.0:
                        G_phi = eval_G_from_phi_table(t_grid, phi_lo, phi_hi, M_phi, b_iv, y_iv)
                        gl = max(G_iv.lo, G_phi.lo)
                        gh = min(G_iv.hi, G_phi.hi)
                        G_iv = FIV(gl, gh) if gl <= gh else G_phi
                else:
                    G_iv = eval_G_from_phi_table(t_grid, phi_lo, phi_hi, M_phi, b_iv, y_iv)
                inv_sqG = F1 / G_iv.sqrt()
                r_orb = FIV(NA(A_iv.lo * y_iv.sqrt().lo, NINF),
                            min(pol0.R.hi, NA(A_iv.hi * y_iv.sqrt().hi, INF)))
                uv_j = lookup_u(u_grid, u_panel, r_orb)
                u_lo_l.append(uv_j.lo)
                u_hi_l.append(uv_j.hi)
                w_lo_l.append(inv_sqG.lo)
                w_hi_l.append(inv_sqG.hi)
            ubar = exact_weighted_avg(u_lo_l, u_hi_l, w_lo_l, w_hi_l)
            lo_v = max(ubar.lo, u_triv.lo)
            hi_v = min(ubar.hi, u_triv.hi)
            row.append(FIV(lo_v, max(lo_v, hi_v)))
        tbl.append(row)
    return A_nodes, h_nodes, tbl


def lookup_ubar(A_nodes, h_nodes, tbl, rp_iv, h_iv):
    NA_t = len(tbl)
    Nh_t = len(tbl[0])
    Rhi = A_nodes[-1]
    i0 = min(NA_t - 1, max(0, int(rp_iv.lo * NA_t / Rhi)))
    i1 = min(NA_t - 1, max(0, int(rp_iv.hi * NA_t / Rhi)))
    while i0 > 0 and A_nodes[i0] > rp_iv.lo:
        i0 -= 1
    while i1 < NA_t - 1 and A_nodes[i1 + 1] < rp_iv.hi:
        i1 += 1
    j0 = min(Nh_t - 1, max(0, int(h_iv.lo * Nh_t)))
    j1 = min(Nh_t - 1, max(0, int(h_iv.hi * Nh_t)))
    while j0 > 0 and h_nodes[j0] > h_iv.lo:
        j0 -= 1
    while j1 < Nh_t - 1 and h_nodes[j1 + 1] < h_iv.hi:
        j1 += 1
    lo_v = INF
    hi_v = NINF
    for i in range(i0, i1 + 1):
        row = tbl[i]
        for j in range(j0, j1 + 1):
            v = row[j]
            if v.lo < lo_v:
                lo_v = v.lo
            if v.hi > hi_v:
                hi_v = v.hi
    return FIV(lo_v, max(lo_v, hi_v))


def eval_Hu_over_psi32(r_iv, u_grid, u_panel, ub_A, ub_h, ub_tbl, u0_hi, N_th=20, N_al=14):
    psi_r, _ = pol0.eval_Psi_M(r_iv)
    c_fac = FIV(8.0) * F2.sqrt() * FPI * pol0.Cs * r_iv.sqr()
    if r_iv.hi < 1e-6:
        return FIV(0.0, (FIV(2.5) * r_iv.sqr() * FIV(u0_hi)).hi)
    s_th = [F0] + [fiv_sin_0_pi2(FHALF_PI * FIV(k) * _INV_INT[N_th]) for k in range(1, N_th)] + [F1]
    c_th = [F1] + [fiv_cos_0_pi2(FHALF_PI * FIV(k) * _INV_INT[N_th]) for k in range(1, N_th)] + [F0]
    s_al = [F0] + [fiv_sin_0_pi2(FHALF_PI * FIV(k) * _INV_INT[N_al]) for k in range(1, N_al)] + [F1]
    c_al = [F1] + [fiv_cos_0_pi2(FHALF_PI * FIV(k) * _INV_INT[N_al]) for k in range(1, N_al)] + [F0]
    total = F0
    for kt in range(N_th):
        st = FIV(s_th[kt].lo, s_th[kt + 1].hi)
        ct = FIV(c_th[kt + 1].lo, c_th[kt].hi)
        w_th = (s_th[kt + 1].pow_int(3) - s_th[kt].pow_int(3)) * _INV_INT[3]
        E_iv = -(psi_r * ct.sqr())
        rE_iv = pol0.invert_Psi(psi_r * ct.sqr())
        rE_iv = FIV(max(r_iv.lo, rE_iv.lo), max(r_iv.lo, rE_iv.lo, rE_iv.hi))
        VE2_iv = F2 * psi_r * st.sqr()
        inner = F0
        for ka in range(N_al):
            sa = FIV(s_al[ka].lo, s_al[ka + 1].hi)
            w_al = c_al[ka] - c_al[ka + 1]
            L2_iv = r_iv.sqr() * VE2_iv * sa.sqr()
            rm_iv, rp_iv = find_tp_from_r(r_iv, E_iv, L2_iv, rE_iv)
            if rp_iv.lo <= 0.0:
                ubar = lookup_u(u_grid, u_panel, FIV(0.0, rp_iv.hi))
            else:
                h_iv = FIV(min(1.0, (rm_iv / rp_iv).lo), min(1.0, (rm_iv / rp_iv).hi))
                ubar = lookup_ubar(ub_A, ub_h, ub_tbl, rp_iv, h_iv)
            inner = inner + w_al * ubar
        total = total + w_th * inner
    return c_fac * total


def eval_S_quad_lo(Iu_nodes, Iu_panel):
    N_Iu = len(Iu_panel)
    s_lo = 0.0
    c_fac = FIV(4.0) * FPI * pol0.Cs
    for iA in range(N_Iu):
        A_iv = FIV(Iu_nodes[iA], Iu_nodes[iA + 1])
        dA = FIV(Iu_nodes[iA + 1]) - FIV(Iu_nodes[iA])
        psi_A, _ = pol0.eval_Psi_M(A_iv)
        F_A = A_iv * pol0.eval_a(A_iv)
        c0_A = lookup_c0(A_iv)
        term = c_fac * dA * psi_A * F_A * Iu_panel[iA].sqr() / c0_A
        s_lo = NA(s_lo + term.lo, NINF)
    return s_lo


# 3A: Slow-mode two-sided enclosure
N_cw = 96
SUB_PER_CW = 6
Nr_u_fine = N_cw * SUB_PER_CW  # 576 fine panels (6 per CW panel!)
u_slow_grid, u_slow_nodes, u_slow_panel = eval_u_picard_table(PWR_SLOW, Nr_u=Nr_u_fine)
Iu_slow_nodes, Iu_slow_panel = precompute_Iu_table(u_slow_grid, u_slow_panel, N_A=320, N_u=220)

max_rat_slow = 0.0
for k in range(N_cw):
    r_iv = FIV(u_slow_grid[k * SUB_PER_CW], u_slow_grid[(k + 1) * SUB_PER_CW])
    qt = eval_power_poly(PWR_SLOW, r_iv)
    assert qt.lo > 0.0
    Su_div = eval_Su_over_psi32(r_iv, Iu_slow_nodes, Iu_slow_panel, N_th=80)
    rat_hi = (FIV(0.75) * Su_div / qt).hi
    if rat_hi > max_rat_slow:
        max_rat_slow = rat_hi

den_slow_hi = 0.0
for k in range(Nr_u_fine):
    r_iv = FIV(u_slow_grid[k], u_slow_grid[k + 1])
    dr = FIV(u_slow_grid[k + 1]) - FIV(u_slow_grid[k])
    psi_iv, _ = pol0.eval_Psi_M(r_iv)
    psi32 = psi_iv * psi_iv.sqrt()
    den_slow_hi = NA(den_slow_hi + (dr * u_slow_panel[k] * psi32 * eval_power_poly(PWR_SLOW, r_iv)).hi, INF)

num_slow_lo = (FIV(0.75) * FIV(eval_S_quad_lo(Iu_slow_nodes, Iu_slow_panel))).lo
lam_slow_lo = (FIV(num_slow_lo) / FIV(den_slow_hi)).lo
c_slow_iv = fiv_ln(F1 + F1 / FIV(lam_slow_lo, max_rat_slow))
print("  [3A Slow-Mode (no P, H)]")
print(f"    ==> CERTIFIED ENCLOSURE: Lambda_2^slow in [{lam_slow_lo:.6f}, {max_rat_slow:.6f}]")
print(f"    ==> CERTIFIED ENCLOSURE: c_*^slow      in [{c_slow_iv.lo:.6f}, {c_slow_iv.hi:.6f}]")

# 3B: Full Lambda_2 two-sided enclosure
u_full_grid, u_full_nodes, u_full_panel = eval_u_picard_table(PWR_FULL, Nr_u=Nr_u_fine)
Iu_full_nodes, Iu_full_panel = precompute_Iu_table(u_full_grid, u_full_panel, N_A=320, N_u=220)
ub_A, ub_h, ub_tbl = precompute_ubar_table(u_full_grid, u_full_panel, N_A=64, N_h=48, N_orb=48, M_phi=24)
assert all(up.lo > 0.0 for up in u_full_panel)
u0_hi = max(up.hi for up in u_full_panel)

NP_full_hi = 0.0
qt_fine_lo = []
for k in range(Nr_u_fine):
    r_iv = FIV(u_full_grid[k], u_full_grid[k + 1])
    dr = FIV(u_full_grid[k + 1]) - FIV(u_full_grid[k])
    psi_iv, _ = pol0.eval_Psi_M(r_iv)
    psi32 = psi_iv * psi_iv.sqrt()
    qt_iv = eval_power_poly(PWR_FULL, r_iv)
    qt_hi = qt_iv.hi
    uv_k = u_full_panel[k]
    qt_fine_lo.append((qt_iv - FIV(2.5) * r_iv.sqr() * uv_k).lo)
    r2_lo = r_iv.sqr().lo
    if (FIV(5.0) * FIV(r2_lo) * FIV(uv_k.hi)).hi <= qt_hi:
        quad_hi = (FIV(qt_hi) * FIV(uv_k.hi) - FIV(2.5) * FIV(r2_lo) * FIV(uv_k.hi).sqr()).hi
    elif (FIV(5.0) * FIV(r2_lo) * FIV(uv_k.lo)).lo >= qt_hi:
        quad_hi = (FIV(qt_hi) * FIV(uv_k.lo) - FIV(2.5) * FIV(r2_lo) * FIV(uv_k.lo).sqr()).hi
    else:
        quad_hi = (FIV(qt_hi).sqr() / (FIV(10.0) * FIV(r2_lo))).hi
    NP_full_hi = NA(NP_full_hi + (dr * psi32 * FIV(quad_hi)).hi, INF)

max_rat_full = 0.0
H_term_hi = 0.0
w_hardy_hi = []
u_cw_lo = []
cw_nodes = [u_full_grid[k * SUB_PER_CW] for k in range(N_cw + 1)]
for k in range(N_cw):
    r0_p = cw_nodes[k]
    r1_p = cw_nodes[k + 1]
    r_iv = FIV(r0_p, r1_p)
    dr = FIV(r1_p) - FIV(r0_p)
    uv = lookup_u(u_full_grid, u_full_panel, r_iv)
    psi_iv, _ = pol0.eval_Psi_M(r_iv)
    psi32 = psi_iv * psi_iv.sqrt()
    Su_div = eval_Su_over_psi32(r_iv, Iu_full_nodes, Iu_full_panel, N_th=80)
    Hu_div = eval_Hu_over_psi32(r_iv, u_full_grid, u_full_panel, ub_A, ub_h, ub_tbl, u0_hi, N_th=20, N_al=14)
    # Use fine 6-subpanel minimum of (qt - 2.5*r^2*u) inside CW panel k (zero r-wrapping!)
    qt_m_p_lo = min(qt_fine_lo[k * SUB_PER_CW + j] for j in range(SUB_PER_CW))
    denom_lo = (FIV(qt_m_p_lo) + FIV(0.25) * FIV(Hu_div.lo)).lo
    assert denom_lo > 0.0, f"Nonpositive denom at panel {k}: {denom_lo}"
    rat_hi = (FIV(0.75) * FIV(Su_div.hi) / FIV(denom_lo)).hi
    if rat_hi > max_rat_full:
        max_rat_full = rat_hi
    wh_k = (FIV(0.25) * uv * Hu_div * psi32).hi
    H_term_hi = NA(H_term_hi + (dr * FIV(wh_k)).hi, INF)
    w_hardy_hi.append(wh_k)
    u_cw_lo.append(uv.lo)

den_full_hi = NA(NP_full_hi + H_term_hi, INF)
num_full_lo = (FIV(0.75) * FIV(eval_S_quad_lo(Iu_full_nodes, Iu_full_panel))).lo
lam_full_lo = (FIV(num_full_lo) / FIV(den_full_hi)).lo

# 1D Hardy inequality check at k_med = 31 (r_* ~ 1.73)
k_med = 31
dr_panel_hi = [(FIV(cw_nodes[k + 1]) - FIV(cw_nodes[k])).hi for k in range(N_cw)]
inv_panel_hi = [None] * N_cw
for k in range(1, N_cw):
    inv_panel_hi[k] = ((F1 / FIV(cw_nodes[k]) - F1 / FIV(cw_nodes[k + 1])) / FIV(u_cw_lo[k]).sqr()).hi
r1_cw = FIV(cw_nodes[1])
S_inv_from1 = 0.0
for j in range(1, k_med):
    S_inv_from1 = NA(S_inv_from1 + inv_panel_hi[j], INF)
B_left_hi = (FIV.rat(5, 24) * (FIV(u0_hi) / FIV(u_cw_lo[0])).sqr() * r1_cw.sqr()
             + FIV.rat(5, 24) * FIV(u0_hi).sqr() * r1_cw.pow_int(3) * FIV(S_inv_from1)).hi
cum_w_L = (FIV(dr_panel_hi[0]) * FIV(w_hardy_hi[0])).hi
for m in range(1, k_med):
    cum_w_L = NA(cum_w_L + (FIV(dr_panel_hi[m]) * FIV(w_hardy_hi[m])).hi, INF)
    s_inv = 0.0
    for j in range(m, k_med):
        s_inv = NA(s_inv + inv_panel_hi[j], INF)
    B_left_hi = max(B_left_hi, NA(cum_w_L * s_inv, INF))

B_right_hi = 0.0
cum_inv_R = 0.0
for m in range(k_med, N_cw):
    cum_inv_R = NA(cum_inv_R + inv_panel_hi[m], INF)
    s_w = 0.0
    for j in range(m, N_cw):
        s_w = NA(s_w + (FIV(dr_panel_hi[j]) * FIV(w_hardy_hi[j])).hi, INF)
    B_right_hi = max(B_right_hi, NA(cum_inv_R * s_w, INF))

hardy_L = NA(4.0 * B_left_hi, INF)
hardy_R = NA(4.0 * B_right_hi, INF)
assert hardy_L < 1.0 and hardy_R < 1.0, f"Hardy failed: 4*B_L={hardy_L}, 4*B_R={hardy_R}"
assert lam_full_lo > Lam4_hi and lam_full_lo > Lam6plus_hi, f"Uniqueness failed: {lam_full_lo} vs {Lam4_hi}"

c_full_iv = fiv_ln(F1 + F1 / FIV(lam_full_lo, max_rat_full))
assert c_slow_iv.lo > c_full_iv.hi, f"Slow-mode separation failed: {c_slow_iv.lo} vs {c_full_iv.hi}"
pct_lo = ((FIV(c_slow_iv.lo) / FIV(c_full_iv.hi) - F1) * FIV(100.0)).lo
print("  [3B Full Lambda_2 (Ground-State Rayleigh Lower + Collatz-Wielandt / Rank-1 H / 1D Hardy Upper)]")
print(f"    1D Hardy at r_*={cw_nodes[k_med]:.4f}: 4*B_left <= {hardy_L:.6f} < 1, 4*B_right <= {hardy_R:.6f} < 1  (PASS)")
print(f"    ==> CERTIFIED ENCLOSURE: Lambda_2 in [{lam_full_lo:.6f}, {max_rat_full:.6f}]")
print(f"    ==> CERTIFIED ENCLOSURE: c_*      in [{c_full_iv.lo:.6f}, {c_full_iv.hi:.6f}]")
print(f"    ==> UNIQUENESS CERTIFIED: Lambda_2 >= {lam_full_lo:.6f} > {Lam4_hi:.6f} >= Lambda_4 > {Lam6plus_hi:.6f} >= Lambda_{{>=6}}")
print(f"    ==> SLOW-MODE SEPARATION: c_*^slow >= {c_slow_iv.lo:.6f} > {c_full_iv.hi:.6f} >= c_* (exceeds by >= {pct_lo:.2f}%)")
print()


# ==============================================================================
# CHECK 4: CERTIFIED EXPLICIT ell = 2 GROWING MODES (s = 2/3, 1/3, 0.15, 0.10, 0.05)
# ==============================================================================
def certify_finite_s_mode(pol, rb_rat, lam_lo_rat,
                          A_min=0.15, A_max=4.2, h_max=5e-4, NA_grid=40, N_al=24):
    rb_iv = FIV.rat(*rb_rat)
    assert rb_iv.hi < pol.R.lo
    N2_iv = FIV.rat(4, 3) * rb_iv
    lam_iv = FIV.rat(*lam_lo_rat)

    one_ms = F1 - pol.s
    exp_b = (FIV(4.0) - pol.s) * FHALF
    _INV_5 = FIV.rat(1, 5)
    _INV_8 = FIV.rat(1, 8)

    def f_test(r_iv):
        if r_iv.lo >= rb_iv.hi:
            return F0
        t_hi = (FIV(r_iv.hi) / rb_iv).hi
        t_lo = (FIV(r_iv.lo) / rb_iv).lo
        v_lo = 0.0 if t_hi >= 1.0 else (F1 - FIV(r_iv.hi) / rb_iv).sqr().lo
        v_hi = 1.0 if t_lo <= 0.0 else (F1 - FIV(r_iv.lo) / rb_iv).sqr().hi
        return FIV(max(0.0, v_lo), max(0.0, v_hi))

    # 1. Global 1D Parseval integral I_tot = int_0^{r_b} r^2 beta_s(r) f(r)^2 dr
    Nr_tot = 96
    I_tot_hi = 0.0
    for k in range(Nr_tot):
        r0 = rb_iv.hi * k / Nr_tot
        r1 = rb_iv.hi * (k + 1) / Nr_tot
        r_iv = FIV(r0, r1)
        dr = FIV(r1) - FIV(r0)
        psi_iv, _ = pol.eval_Psi_M(r_iv)
        fv = f_test(r_iv)
        r_pow = fiv_pow_pos(r_iv, one_ms) if r0 > 0.0 else FIV(0.0, fiv_pow_pos(FIV(r1), one_ms).hi)
        term = dr * pol.c_B * r_pow * fiv_pow_pos(psi_iv, exp_b) * fv.sqr()
        I_tot_hi = NA(I_tot_hi + term.hi, INF)

    def eval_Qt(A_iv, y_iv, pA=None, aA=None):
        if pA is None:
            pA, _ = pol.eval_Psi_M(A_iv)
        if aA is None:
            aA = pol.eval_a(A_iv)
        A2h = FHALF * A_iv.sqr()
        b_lo = (A2h * aA).lo
        b_hi = (A2h * pol.eval_a(A_iv * y_iv.sqrt())).hi if y_iv.lo > 1e-12 else (F1 - pA).hi
        if y_iv.hi <= 0.72:
            p_ylo = F1 if y_iv.lo == 0.0 else pol.eval_Psi_M(A_iv * FIV(y_iv.lo).sqrt())[0]
            p_yhi = pol.eval_Psi_M(A_iv * FIV(y_iv.hi).sqrt())[0]
            dd_hi = ((p_ylo - pA) / (F1 - FIV(y_iv.lo))).hi
            dd_lo = ((p_yhi - pA) / (F1 - FIV(y_iv.hi))).lo
            b_lo = max(b_lo, dd_lo)
            b_hi = min(b_hi, dd_hi)
        else:
            Nsub = 5
            acc = F0
            for j in range(Nsub):
                xi = FIV((FIV(j) * _INV_5).lo, 1.0 if j == Nsub - 1 else (FIV(j + 1) * _INV_5).hi)
                t_iv = y_iv + (F1 - y_iv) * xi
                t_iv = FIV(max(0.0, t_iv.lo), min(1.0, t_iv.hi))
                acc = acc + pol.eval_a(A_iv * t_iv.sqrt()) * _INV_5
            q_iv = A2h * acc
            b_lo = max(b_lo, q_iv.lo)
            b_hi = min(b_hi, q_iv.hi)
        return FIV(b_lo, max(b_lo, b_hi))

    def eval_Phit_w(A_iv, w0, w1, pA, A_2ms):
        w_iv = FIV(w0, w1)
        t_iv = w_iv.sqr()
        if w0 == 0.0:
            r1 = FIV(NA(A_iv.hi * w1, INF))
            t1_hi = (FHALF * fiv_pow_pos(r1, pol.two_ms) / pol.three_ms).hi
            term1 = FIV(0.0, t1_hi)
        else:
            r_w = A_iv * w_iv
            _, M_w = pol.eval_Psi_M(r_w)
            term1 = FHALF * M_w / r_w
        lo_v = 0.0
        hi_v = INF
        if w1 <= 0.72:
            p_w0 = F1 if w0 == 0.0 else pol.eval_Psi_M(A_iv * FIV(w0))[0]
            p_w1 = pol.eval_Psi_M(A_iv * FIV(w1))[0]
            qt_lo = ((p_w1 - pA) / (F1 - FIV(w1).sqr())).lo
            qt_hi = ((p_w0 - pA) / (F1 - FIV(w0).sqr())).hi
            qt_iv = FIV(max(0.0, qt_lo), max(0.0, qt_hi))
            cf = (qt_iv - term1) / (F1 - t_iv)
            lo_v = max(lo_v, cf.lo)
            hi_v = min(hi_v, cf.hi)
        if w0 >= 0.35 or lo_v <= 0.0:
            Neta = 8
            term2 = F0
            for j in range(Neta):
                eta = FIV(j / Neta, (j + 1) / Neta)
                v_iv = w_iv + (F1 - w_iv) * eta
                v_iv = FIV(max(0.0, v_iv.lo), min(1.0, v_iv.hi))
                psi_v, _ = pol.eval_Psi_M(A_iv * v_iv)
                v_1ms = (fiv_pow_pos(v_iv, one_ms) if v_iv.lo > 0.0
                         else FIV(0.0, fiv_pow_pos(FIV(v_iv.hi), one_ms).hi))
                psi_p = (fiv_pow_pos(psi_v, pol.p) if psi_v.lo > 0.0
                         else FIV(0.0, fiv_pow_pos(FIV(psi_v.hi), pol.p).hi))
                term2 = term2 + _INV_8 * psi_p * v_1ms * (F1 - eta)
            pos_iv = (term1 + A_2ms * term2) / (F1 + w_iv).sqr()
            lo_v = max(lo_v, pos_iv.lo)
            hi_v = min(hi_v, pos_iv.hi)
        return FIV(lo_v, max(lo_v, hi_v))

    M_PHI = 32
    T_GRID_PHI = [(k * k) / float(M_PHI * M_PHI) for k in range(M_PHI + 1)]

    def build_phi_table(A_iv):
        pA, _ = pol.eval_Psi_M(A_iv)
        A_2ms = fiv_pow_pos(A_iv, pol.two_ms)
        plo = []
        phi = []
        for k in range(M_PHI):
            iv = eval_Phit_w(A_iv, k / M_PHI, (k + 1) / M_PHI, pA, A_2ms)
            plo.append(iv.lo)
            phi.append(iv.hi)
        return plo, phi

    def eval_Gt_from_table(plo, phi, b_iv, y_iv):
        def idx_of(t):
            i = min(M_PHI - 1, max(0, int(math.sqrt(max(0.0, t)) * M_PHI)))
            while i > 0 and T_GRID_PHI[i] > t:
                i -= 1
            while i < M_PHI - 1 and T_GRID_PHI[i + 1] <= t:
                i += 1
            return i

        def range_b(t0, t1):
            i0 = idx_of(t0)
            i1 = idx_of(t1)
            while i1 < M_PHI - 1 and T_GRID_PHI[i1 + 1] < t1:
                i1 += 1
            return min(plo[k] for k in range(i0, i1 + 1)), max(phi[k] for k in range(i0, i1 + 1))

        b0, b1 = b_iv.lo, b_iv.hi
        y0, y1 = y_iv.lo, y_iv.hi
        if y0 <= b1 + 1e-12:
            lo_v, hi_v = range_b(b0, y1)
            return FIV(lo_v, hi_v)
        L_mid = FIV(y0) - FIV(b1)
        i_s = idx_of(b1)
        i_e = idx_of(y0)
        while i_e < M_PHI - 1 and T_GRID_PHI[i_e + 1] < y0:
            i_e += 1
        I_lo = 0.0
        I_hi = 0.0
        for k in range(i_s, i_e + 1):
            a_k = max(b1, T_GRID_PHI[k])
            c_k = min(y0, T_GRID_PHI[k + 1])
            if c_k > a_k:
                dk = FIV(c_k) - FIV(a_k)
                I_lo = NA(I_lo + (dk * FIV(plo[k])).lo, NINF)
                I_hi = NA(I_hi + (dk * FIV(phi[k])).hi, INF)
        v1_lo, v1_hi = range_b(b0, b1)
        v3_lo, v3_hi = range_b(y0, y1)
        W1 = (FIV(b1) - FIV(b0)).hi
        W3 = (FIV(y1) - FIV(y0)).hi
        g_lo = INF
        g_hi = NINF
        for w1 in (0.0, W1):
            for w3 in (0.0, W3):
                den_iv = L_mid + FIV(w1) + FIV(w3)
                g_lo = min(g_lo, ((FIV(I_lo) + FIV(w1) * FIV(v1_lo) + FIV(w3) * FIV(v3_lo)) / den_iv).lo)
                g_hi = max(g_hi, ((FIV(I_hi) + FIV(w1) * FIV(v1_hi) + FIV(w3) * FIV(v3_hi)) / den_iv).hi)
        return FIV(g_lo, max(g_lo, g_hi))

    # 2. Universal phase-space frequency gap d_rig(s) = 2*(2*pi - Delta_max(s)) / T_max(s)
    T_max_hi = (FTWO_PI * (pol.R.pow_int(3) / pol.M_tot).sqrt()).hi

    def find_A_max(h_f):
        if h_f == 0.0:
            return pol.R
        if h_f >= 1.0:
            def g_lo(r):
                p, M = pol.eval_Psi_M_pt(r)
                return (F2 * p - M / FIV(r)).lo

            def g_hi(r):
                p, M = pol.eval_Psi_M_pt(r)
                return (F2 * p - M / FIV(r)).hi

            lo, hi = pol.r0, pol.R.lo
            for _ in range(30):
                m = 0.5 * (lo + hi)
                if g_lo(m) > 0.0:
                    lo = m
                else:
                    hi = m
            r_lo = lo
            lo, hi = r_lo, pol.R.hi
            for _ in range(30):
                m = 0.5 * (lo + hi)
                if g_hi(m) < 0.0:
                    hi = m
                else:
                    lo = m
            return FIV(r_lo, max(r_lo, hi))
        b_f = FIV(h_f).sqr()

        def g_lo(A):
            pA, _ = pol.eval_Psi_M_pt(A)
            pAh, _ = pol.eval_Psi_M(FIV(A) * FIV(h_f))
            return (pA - b_f * pAh).lo

        def g_hi(A):
            pA, _ = pol.eval_Psi_M_pt(A)
            pAh, _ = pol.eval_Psi_M(FIV(A) * FIV(h_f))
            return (pA - b_f * pAh).hi

        lo, hi = pol.r0, pol.R.lo
        for _ in range(30):
            m = 0.5 * (lo + hi)
            if g_lo(m) > 0.0:
                lo = m
            else:
                hi = m
        A_lo = lo
        lo, hi = A_lo, pol.R.hi
        for _ in range(30):
            m = 0.5 * (lo + hi)
            if g_hi(m) < 0.0:
                hi = m
            else:
                lo = m
        return FIV(A_lo, max(A_lo, hi))

    Npsi_d = 24
    dpsi_d = FHALF_PI * _INV_INT[Npsi_d]
    sin2_d_pt = [F0] + [fiv_sin_0_pi2(FHALF_PI * FIV(k) * _INV_INT[Npsi_d]).sqr()
                        for k in range(1, Npsi_d)] + [F1]
    cos2_d_pt = [F1] + [fiv_cos_0_pi2(FHALF_PI * FIV(k) * _INV_INT[Npsi_d]).sqr()
                        for k in range(1, Npsi_d)] + [F0]

    h_d_nodes = [0.0, 1 / 256, 1 / 128, 1 / 64, 1 / 32] + [k / 32.0 for k in range(2, 33)]
    Delta_max_hi = 0.0
    A_E0 = [find_A_max(hv) for hv in h_d_nodes]
    for j in range(len(h_d_nodes) - 1):
        h_iv = FIV(h_d_nodes[j], h_d_nodes[j + 1])
        b_iv = h_iv.sqr()
        A_iv = A_E0[j] if j >= 1 else FIV(A_E0[1].lo, A_E0[0].hi)
        plo_d, phi_d = build_phi_table(A_iv)
        pA_d, _ = pol.eval_Psi_M(A_iv)
        aA_d = pol.eval_a(A_iv)
        if j == 0:
            y_star = FIV.rat(1, 256)
            b1_iv = FIV(b_iv.hi)
            Q0_hi = eval_Qt(A_iv, F0, pA_d, aA_d).hi
            G_lo_1 = eval_Gt_from_table(plo_d, phi_d, F0, FIV(0.0, y_star.hi)).lo
            G_lo_2 = eval_Gt_from_table(plo_d, phi_d, FIV(0.0, b_iv.hi), FIV(y_star.lo, 1.0)).lo
            p1 = (FPI / (F1 - y_star).sqrt() * (FIV(Q0_hi) / FIV(G_lo_1)).sqrt()).hi
            c_y = (F1 - b1_iv / y_star).sqrt()
            int_y2 = F2 * ((F1 - y_star) / y_star).sqrt()
            p2 = (FIV(h_iv.hi) * (FIV(Q0_hi) / FIV(G_lo_2)).sqrt() * int_y2 / c_y).hi
            D_hi = NA(p1 + p2, INF)
        else:
            Qb = eval_Qt(A_iv, b_iv, pA_d, aA_d)
            D_hi = 0.0
            for kp in range(Npsi_d):
                y_lo = (F1 / (sin2_d_pt[kp] + cos2_d_pt[kp] / FIV(b_iv.lo))).lo
                y_hi = (1.0 if kp == Npsi_d - 1
                        else (F1 / (sin2_d_pt[kp + 1] + cos2_d_pt[kp + 1] / FIV(b_iv.hi))).hi)
                y_iv = FIV(max(b_iv.lo, y_lo), min(1.0, y_hi))
                Gy = eval_Gt_from_table(plo_d, phi_d, b_iv, y_iv)
                if y_iv.lo > 1.8 * b_iv.hi:
                    Qy = eval_Qt(A_iv, y_iv, pA_d, aA_d)
                    g_ex = Qy - (Qb - Qy) / (y_iv / b_iv - F1)
                    gl = max(Gy.lo, g_ex.lo)
                    gh = min(Gy.hi, g_ex.hi)
                    if gl <= gh:
                        Gy = FIV(gl, gh)
                D_hi = NA(D_hi + (F2 * dpsi_d * (Qb / Gy).sqrt()).hi, INF)
        if D_hi > Delta_max_hi:
            Delta_max_hi = D_hi

    assert Delta_max_hi < FTWO_PI.lo
    d_rig = (F2 * (FTWO_PI - FIV(Delta_max_hi)) / FIV(T_max_hi)).lo
    assert d_rig > 0.0
    glob_neg_hi = (FIV(1.5) * FIV(I_tot_hi) / FIV(d_rig)).hi

    # 3. 1D Analytical-h Resonant Integral over A in [A_min, A_max], h in (0, h_max]
    hmax_iv = FIV(h_max, h_max)
    bmax_iv = hmax_iv.sqr()
    one_mb = F1 - bmax_iv

    if pol.s.hi >= 0.3:
        al_star = 0.008
        al_low = [0.008, 0.012, 0.018, 0.027, 0.04, 0.06, 0.09, 0.14]
    else:
        al_star = 0.025
        al_low = [0.025, 0.035, 0.05, 0.07, 0.095, 0.13, 0.17, 0.21]
    al_c_nodes = (al_low
                  + [0.25 + (FHALF_PI.lo - 0.25) * k / 16.0 for k in range(16)]
                  + [FHALF_PI.lo])
    Nc = len(al_c_nodes) - 1
    assert al_c_nodes[0] == al_star and al_c_nodes[-1] <= FHALF_PI.lo
    assert all(al_c_nodes[k] < al_c_nodes[k + 1] for k in range(Nc))
    dal_c_lo = [FIV(al_c_nodes[k + 1]) - FIV(al_c_nodes[k]) for k in range(Nc)]
    dal_c_hi = [dal_c_lo[k] if k < Nc - 1 else (FHALF_PI - FIV(al_c_nodes[k])) for k in range(Nc)]
    s2_c_pt = [fiv_sin_pt(al_c_nodes[k]).sqr() for k in range(Nc)] + [F1]
    y_c_min = [s2_c_pt[k].lo for k in range(Nc)]
    y_c_max = [min(1.0, (bmax_iv + one_mb * s2_c_pt[k + 1]).hi) for k in range(Nc)]

    tail_al_fac = (fiv_pow_pos(FHALF_PI, pol.s) * fiv_pow_pos(FIV(al_star), one_ms)
                   / (one_ms * fiv_pow_pos(one_mb, pol.s * FHALF))).hi
    y_star_hi = min(1.0, (bmax_iv + one_mb * fiv_sin_pt(al_star).sqr()).hi)

    def eval_c_bounds_ptA(A_f):
        Ap = FIV(A_f, A_f)
        pA, _ = pol.eval_Psi_M_pt(A_f)
        aA = pol.eval_a_pt(A_f)
        Q0 = F1 - pA
        Qb_lo = eval_Qt(Ap, bmax_iv, pA, aA).lo
        Qb_hi = Q0.hi
        sqQ0_hi = FIV(Qb_hi).sqrt()
        sqQb_lo = FIV(Qb_lo).sqrt()
        Q_min_hi = [eval_Qt(Ap, FIV(y_c_min[k], y_c_min[k]), pA, aA).hi for k in range(Nc)]
        Q_max_lo = [eval_Qt(Ap, FIV(y_c_max[k], y_c_max[k]), pA, aA).lo for k in range(Nc)]
        c_lo = 0.0
        c_hi = 0.0
        for k in range(Nc):
            ymin = y_c_min[k]
            ymax = y_c_max[k]
            Qy_hi = Q_min_hi[k]
            Qy_lo = Q_max_lo[k]
            d_lo = max(0.0, NA(Qb_lo - Qy_hi, NINF))
            if d_lo > 0.0:
                sqQy_hi = FIV(Qy_hi).sqrt()
                t_lo = (F2 * dal_c_lo[k] * FIV(d_lo)
                        / (FIV(ymax) * sqQy_hi * (sqQ0_hi + sqQy_hi))).lo
                c_lo = NA(c_lo + t_lo, NINF)
            rat_bm = (bmax_iv / FIV(ymin)).hi
            inv_1m = (F1 / (F1 - FIV(rat_bm))).hi
            d_hi = NA(max(0.0, (FIV(Qb_hi) - FIV(Qy_lo)).hi) * inv_1m, INF)
            g_lo = NA(Qy_lo - (bmax_iv * FIV(Qb_hi) / (FIV(ymin) - bmax_iv)).hi, NINF)
            assert g_lo > 0.0
            sqG_lo = FIV(g_lo).sqrt()
            t_hi = (F2 * dal_c_hi[k] * FIV(d_hi)
                    / (FIV(ymin) * sqG_lo * (sqQb_lo + sqG_lo))).hi
            c_hi = NA(c_hi + t_hi, INF)
        A2ms = fiv_pow_pos(Ap, pol.two_ms)
        g_star_lo = NA(Q0.lo - (A2ms * fiv_pow_pos(FIV(y_star_hi).sqrt(), pol.two_ms) / pol.two_ms).hi, NINF)
        assert g_star_lo > 0.0
        sqGs_lo = FIV(g_star_lo).sqrt()
        tail_hi = (F2 * A2ms * FIV(tail_al_fac) / (pol.two_ms * sqGs_lo * (sqQb_lo + sqGs_lo))).hi
        c_hi = NA(c_hi + tail_hi, INF)
        return c_lo, c_hi

    al_nd = ([0.0, 0.03]
             + [0.03 + (FHALF_PI.lo - 0.03) * k / (N_al - 1) for k in range(1, N_al - 1)]
             + [FHALF_PI.lo])
    assert all(al_nd[k] < al_nd[k + 1] for k in range(N_al)) and al_nd[-1] <= FHALF_PI.lo
    dal_lo_list = [FIV(al_nd[k + 1]) - FIV(al_nd[k]) for k in range(N_al)]
    dal_hi_list = [dal_lo_list[k] if k < N_al - 1 else (FHALF_PI - FIV(al_nd[k])) for k in range(N_al)]
    sin_al_pt = [F0] + [fiv_sin_pt(al_nd[k]) for k in range(1, N_al)] + [F1]
    cos_al_pt = [F1] + [fiv_cos_pt(al_nd[k]) for k in range(1, N_al)] + [F0]
    cot_al_pt = [None] + [cos_al_pt[k] / sin_al_pt[k] for k in range(1, N_al)] + [F0]
    y_al_min = [sin_al_pt[k].sqr().lo for k in range(N_al)]
    y_al_max = [min(1.0, (bmax_iv + one_mb * sin_al_pt[k + 1].sqr()).hi) for k in range(N_al)]
    sq_ymin_lo = [FIV(y_al_min[k]).sqrt().lo for k in range(N_al)]
    sq_ymax_hi = [FIV(y_al_max[k]).sqrt().hi for k in range(N_al)]

    A_hi_cap = min(A_max, pol.R.lo - 0.1)
    A_nodes = [A_min + (A_hi_cap - A_min) * k / NA_grid for k in range(NA_grid + 1)]
    assert A_nodes[0] > 0.0 and A_nodes[-1] < pol.R.lo
    assert all(A_nodes[k] < A_nodes[k + 1] for k in range(NA_grid))
    c_pt = [eval_c_bounds_ptA(A_nodes[iA]) for iA in range(NA_grid + 1)]

    K_pos_lo = 0.0
    sqrt2_iv = F2.sqrt()
    inv_lam_s = fiv_pow_pos(F1 / lam_iv, pol.s)

    for iA in range(NA_grid):
        A_iv = FIV(A_nodes[iA], A_nodes[iA + 1])
        dA = FIV(A_nodes[iA + 1]) - FIV(A_nodes[iA])
        psi_A, M_A = pol.eval_Psi_M(A_iv)
        a_A = pol.eval_a(A_iv)
        F_A = M_A / A_iv.sqr()
        Q0_A = F1 - psi_A
        A_2ms = fiv_pow_pos(A_iv, pol.two_ms)

        Qb_lo = eval_Qt(A_iv, bmax_iv, psi_A, a_A).lo
        Qb_hi = Q0_A.hi
        Qb_iv = FIV(Qb_lo, max(Qb_lo, Qb_hi))
        negE_lo = NA(psi_A.lo - (bmax_iv * Qb_iv).hi, NINF)
        if negE_lo <= 0.0:
            continue
        L_over_h_hi = (A_iv * (F2 * Qb_iv).sqrt()).hi
        Gb_lo = NA(Q0_A.lo - (A_2ms * fiv_pow_pos(hmax_iv, pol.two_ms) / pol.two_ms).hi, NINF)
        af_lo = (A_iv * F_A - F2 * bmax_iv * Qb_iv).lo
        if Gb_lo <= 0.0 or af_lo <= 0.0:
            continue
        J_lo = ((F2 / FIV(Qb_hi)).sqrt() * FIV(af_lo) * FIV(Gb_lo)).lo

        c_lo = c_pt[iA][0]
        c_hi = c_pt[iA + 1][1]
        if c_lo <= 0.0:
            continue

        dth_lo_list = [None] * N_al
        dth_hi_list = [None] * N_al
        f_list = [None] * N_al
        dphi_hi_list = [0.0] * N_al
        for ka in range(N_al - 1, -1, -1):
            ymin = y_al_min[ka]
            ymax = y_al_max[ka]
            r_iv = FIV(NA(A_iv.lo * sq_ymin_lo[ka], NINF), NA(A_iv.hi * sq_ymax_hi[ka], INF))
            f_list[ka] = f_test(r_iv)
            if ka == 0:
                g_lo = NA(Q0_A.lo - (A_2ms * fiv_pow_pos(FIV(sq_ymax_hi[0]), pol.two_ms) / pol.two_ms).hi, NINF)
                Gy = FIV(g_lo, max(g_lo, Q0_A.hi))
            else:
                Qy_lo = eval_Qt(A_iv, FIV(ymax, ymax), psi_A, a_A).lo
                Qy_hi = eval_Qt(A_iv, FIV(ymin, ymin), psi_A, a_A).hi
                g_lo = NA(Qy_lo - (bmax_iv * FIV(Qb_hi) / (FIV(ymin) - bmax_iv)).hi, NINF)
                Gy = FIV(g_lo, max(g_lo, Qy_hi))
                dc_k = cot_al_pt[ka] - cot_al_pt[ka + 1]
                dphi_hi_list[ka] = (hmax_iv * dc_k * (FIV(Qb_hi) / FIV(g_lo)).sqrt()).hi
            sqG = Gy.sqrt()
            dth_lo_list[ka] = (dal_lo_list[ka] / FIV(sqG.hi)).lo
            dth_hi_list[ka] = (dal_hi_list[ka] / FIV(sqG.lo)).hi

        half_T_lo = 0.0
        half_T_hi = 0.0
        for ka in range(N_al):
            half_T_lo = NA(half_T_lo + dth_lo_list[ka], NINF)
            half_T_hi = NA(half_T_hi + dth_hi_list[ka], INF)
        half_T_hat = FIV(half_T_lo, max(half_T_lo, half_T_hi))
        T_iv = sqrt2_iv * A_iv * half_T_hat

        th_max = NA(c_hi * h_max, INF)
        phi_hi_acc = 0.0
        int_hat_lo = 0.0
        for ka in range(N_al - 1, -1, -1):
            fv = f_list[ka]
            if ka == 0:
                int_hat_lo = NA(int_hat_lo - (FIV(dth_hi_list[ka]) * fv).hi, NINF)
            else:
                phi_hi_acc = NA(phi_hi_acc + dphi_hi_list[ka], INF)
                ph_max = max(NA(2.0 * phi_hi_acc, INF), th_max)
                cos_lo = fiv_cos_any(FIV(0.0, ph_max)).lo
                if cos_lo >= 0.0:
                    int_hat_lo = NA(int_hat_lo + (FIV(dth_lo_list[ka]) * FIV(fv.lo) * FIV(cos_lo)).lo, NINF)
                else:
                    int_hat_lo = NA(int_hat_lo + (FIV(dth_hi_list[ka]) * FIV(fv.hi) * FIV(cos_lo)).lo, NINF)

        if int_hat_lo <= 0.0:
            continue

        T_am1_sq_lo = (sqrt2_iv * FIV(A_iv.lo) * FIV(int_hat_lo).sqr() / FIV(half_T_hat.hi)).lo
        kap_lo = (F2 * FIV(c_lo) / FIV(T_iv.hi)).lo
        kap_hi = (F2 * FIV(c_hi) / FIV(T_iv.lo)).hi
        rho_iv = (FIV(kap_hi) / FIV(kap_lo)).sqrt()
        X_lo = (FIV(kap_hi) * hmax_iv / lam_iv).lo
        if X_lo <= rho_iv.hi:
            continue

        p1_lo = (inv_lam_s / fiv_pow_pos(FIV(kap_lo), one_ms)
                 * (F2 / (F1 + F1 / rho_iv.sqr()))
                 * fiv_pow_pos(F1 / rho_iv, pol.two_ms) / pol.two_ms).lo
        kap_hi_fac = inv_lam_s / fiv_pow_pos(FIV(kap_hi), one_ms)
        x1_f = min(X_lo, max(rho_iv.hi, 4.0))
        p2a_lo = 0.0
        if x1_f > rho_iv.hi:
            num_a = F1 / fiv_pow_pos(FIV(rho_iv.hi), pol.s) - F1 / fiv_pow_pos(FIV(x1_f), pol.s)
            if num_a.lo > 0.0:
                p2a_lo = (kap_hi_fac * (F2 / (F1 + F1 / FIV(rho_iv.hi).sqr())) * num_a / pol.s).lo
        p2b_lo = 0.0
        if X_lo > x1_f:
            num_b = F1 / fiv_pow_pos(FIV(x1_f), pol.s) - F1 / fiv_pow_pos(FIV(X_lo), pol.s)
            if num_b.lo > 0.0:
                p2b_lo = (kap_hi_fac * (F2 / (F1 + F1 / FIV(x1_f).sqr())) * num_b / pol.s).lo
        I_h_lo = NA(p1_lo + NA(p2a_lo + p2b_lo, NINF), NINF)

        row_lo = (FIV(0.75) * FTWO_PI * pol.Cs * dA * FIV(J_lo) * pol.s * FIV(negE_lo)
                  / fiv_pow_pos(FIV(L_over_h_hi), pol.s) * FIV(T_am1_sq_lo) * FIV(I_h_lo)).lo
        K_pos_lo = NA(K_pos_lo + row_lo, NINF)

    K_net_lo = NA(K_pos_lo - glob_neg_hi, NINF)
    margin = NA(K_net_lo - N2_iv.hi, NINF)
    return {
        "N2": N2_iv,
        "Delta_max_hi": Delta_max_hi,
        "T_max_hi": T_max_hi,
        "d_rig": d_rig,
        "I_tot_hi": I_tot_hi,
        "glob_neg_hi": glob_neg_hi,
        "K_pos_lo": K_pos_lo,
        "K_net_lo": K_net_lo,
        "margin": margin,
        "ratio_lo": (FIV(K_net_lo) / FIV(N2_iv.hi)).lo,
        "lam_lo": lam_iv.lo,
        "lam_hi": pol.lam_up_elem,
    }


print("=== CHECK 4: Certified Explicit ell = 2 Growing Modes (s = 2/3, 1/3, 0.15, 0.10, 0.05) ===")
milestones = [
    ("s=2/3",  (4, 1), (1, 10**5),  "Model B (s=2/3)"),
    ("s=1/3",  (4, 1), (1, 10**6),  "Model C (s=1/3)"),
    ("s=0.15", (4, 1), (1, 10**8),  "Weak anisotropy (s=0.15)"),
    ("s=0.10", (4, 1), (1, 10**10), "Deep weak (s=0.10)"),
    ("s=0.05", (4, 1), (1, 10**18), "Ultra-weak (s=0.05)"),
]
for _key, _rb_r, _lam_r, _desc in milestones:
    _res = certify_finite_s_mode(
        polys[_key], _rb_r, _lam_r, A_min=0.15, A_max=4.2, h_max=5e-4, NA_grid=40, N_al=24
    )
    assert _res["margin"] > 0.0, f"Check 4 failed for {_key}: {_res}"
    pos_r = (FIV(_res["K_pos_lo"]) / FIV(_res["N2"].hi)).lo
    neg_r = (FIV(_res["glob_neg_hi"]) / FIV(_res["N2"].lo)).hi
    print(f"  {_key:6s} [{_desc:24s}]: lam_* in ({_res['lam_lo']:.3e}, {_res['lam_hi']:.6f}) | "
          f"ratio>={_res['ratio_lo']:.4f} (pos/N2>={pos_r:.3f}, gneg/N2<={neg_r:.3f}, "
          f"Dmax<={_res['Delta_max_hi']:.4f}, d_rig>={_res['d_rig']:.5f}) PASS")
print()


# ==============================================================================
# CHECK 5: EXACT ALGEBRAIC / RATIONAL IDENTITY VERIFICATIONS OVER Q
# ==============================================================================
print("=== CHECK 5: Exact Rational and Algebraic Identity Verification ===")

# 1. Exact sectoral denominator identity:
#    (t^2 + 4)*[(y + 1 - t^2)^2 + 4*t^2] - 4*(y + 1)^2 == t^2*(y - t^2 - 3)^2
for _y in [Fraction(0), Fraction(1, 3), Fraction(5, 2), Fraction(17, 4)]:
    for _t in [Fraction(0), Fraction(1, 2), Fraction(2), Fraction(7, 3)]:
        _lhs = (_t * _t + 4) * ((_y + 1 - _t * _t) ** 2 + 4 * _t * _t) - 4 * (_y + 1) ** 2
        _rhs = _t * _t * (_y - _t * _t - 3) ** 2
        assert _lhs == _rhs
print("  [OK] Sectoral denominator identity verified exactly over Q.")

# 2. Exact monotonicity derivative numerator for d/dc [(X + 2c)/(X^2 + 2cX + R^4)]:
#    2*(X^2 + 2cX + R^4) - (X + 2c)*(2X) == 2*R^4
for _X in [Fraction(0), Fraction(3, 5), Fraction(7)]:
    for _c in [Fraction(-2), Fraction(0), Fraction(5, 3)]:
        for _R2 in [Fraction(1), Fraction(4, 3), Fraction(9)]:
            _num = 2 * (_X * _X + 2 * _c * _X + _R2 * _R2) - (_X + 2 * _c) * (2 * _X)
            assert _num == 2 * _R2 * _R2
print("  [OK] Low-frequency complex multiplier monotonicity identity verified exactly over Q.")

# 3. Exact Dirichlet energy N_2[f] = int_0^{r_b} (r^2 f'(r)^2 + 6 f(r)^2) dr == (4/3)*r_b
#    for f(r) = (1 - r/r_b)^2 * 1_{[0, r_b]}(r):
def _exact_int_01(coeffs):
    return sum(c * Fraction(1, k + 1) for k, c in enumerate(coeffs))


def _poly_mul(a, b):
    res = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            res[i + j] += ai * bj
    return res


_f_poly = [Fraction(1), Fraction(-2), Fraction(1)]       # (1 - t)^2
_fp_poly = [Fraction(-2), Fraction(2)]                   # d/dt (1 - t)^2 = -2 + 2t
_t2_poly = [Fraction(0), Fraction(0), Fraction(1)]       # t^2
_N2_unit = _exact_int_01(_poly_mul(_t2_poly, _poly_mul(_fp_poly, _fp_poly))) + 6 * _exact_int_01(_poly_mul(_f_poly, _f_poly))
assert _N2_unit == Fraction(4, 3)
print("  [OK] Exact test-function energy N_2[(1 - r/r_b)^2] = (4/3)*r_b verified over Q.")

# 4. Exact Legendre weights p_{2j, 0} and sum_m p_{2, m} = 1 (p_{2,0} = 1/4, p_{2,+-2} = 3/8)
for _j, _exp in [(1, Fraction(1, 4)), (2, Fraction(9, 64)), (3, Fraction(25, 256))]:
    _p_l0 = (Fraction(math.comb(2 * _j, _j), 4 ** _j)) ** 2
    assert _p_l0 == _exp
assert Fraction(1, 4) + 2 * Fraction(3, 8) == Fraction(1)
print("  [OK] Legendre weights p_{2,0}=1/4, p_{2,+-2}=3/8, p_{4,0}=9/64, p_{6,0}=25/256 verified over Q.")

# 5. Exact origin limit c_0(0) = sqrt(3)*pi / 32 inside certified c_0([0, R0/N_c0]) enclosure
_c0_origin = (DIV(3).sqrt() * DPI / DIV(32)).to_fiv()
assert c0_table[0].lo <= _c0_origin.lo and _c0_origin.hi <= c0_table[0].hi
print(f"  [OK] Origin precession slope c_0(0) = sqrt(3)*pi/32 = {_c0_origin} inside c_0([0, R0/{N_c0}]).")

print("\nALL 5 RIGOROUS VERIFICATION CHECKS PASSED.")
