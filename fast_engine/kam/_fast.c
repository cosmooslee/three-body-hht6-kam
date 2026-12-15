/*
 * _fast.c -- C acceleration core for the HHT6 KAM pipeline (fast_engine).
 *
 * Replaces the Python-level ball arithmetic of kam/series.py and the spatial jet
 * recurrence of kam/local.py with FLINT C calls on the very shared library
 * python-flint itself loads, so every operation runs on the same arithmetic
 * backend with the same rounding.  The Python orchestration around it is kept
 * unchanged, which makes the results directly comparable with the original
 * engine.
 *
 * No link-time dependency beyond libc: FLINT symbols come from the libflint
 * that python-flint has already mapped into the process.
 */
#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include "flint.h"
#include "arf.h"
#include "arb.h"
#include "acb.h"
#include "mag.h"
#include "arb_poly.h"
#include "arb_mat.h"
#include "fmpq.h"

static slong g_prec = 200;

/* ------------------------------------------------------------------ errors */

static PyObject *g_rejected = NULL;

static int
reject(const char *msg)
{
    if (g_rejected != NULL) PyErr_SetString(g_rejected, msg);
    else PyErr_SetString(PyExc_ArithmeticError, msg);
    return -1;
}

/* ------------------------------------------------------- scalar conversion */

static int
fmpz_from_py(fmpz_t out, PyObject *o)
{
    PyObject *s;
    const char *cs;
    if (!PyLong_Check(o)) {
        PyErr_SetString(PyExc_TypeError, "expected an int mantissa");
        return -1;
    }
    s = PyObject_Str(o);
    if (s == NULL) return -1;
    cs = PyUnicode_AsUTF8(s);
    if (cs == NULL) { Py_DECREF(s); return -1; }
    if (fmpz_set_str(out, cs, 10) != 0) {
        Py_DECREF(s);
        PyErr_SetString(PyExc_ValueError, "bad integer mantissa");
        return -1;
    }
    Py_DECREF(s);
    return 0;
}

static PyObject *
py_from_fmpz(const fmpz_t x)
{
    char *s = fmpz_get_str(NULL, 10, x);
    PyObject *r = PyLong_FromString(s, NULL, 10);
    flint_free(s);
    return r;
}

/* ((mid_man, mid_exp), (rad_man, rad_exp)) -> arb    (== kam.local.unpack) */
static int
arb_from_py(arb_t x, PyObject *o)
{
    PyObject *mid, *rad, *m, *e, *rm, *re;
    fmpz_t z;
    slong rex;
    ulong rman;
    long l;

    if (!PyTuple_Check(o) || PyTuple_GET_SIZE(o) != 2)
        goto bad;
    mid = PyTuple_GET_ITEM(o, 0);
    rad = PyTuple_GET_ITEM(o, 1);
    if (!PyTuple_Check(mid) || PyTuple_GET_SIZE(mid) != 2 ||
        !PyTuple_Check(rad) || PyTuple_GET_SIZE(rad) != 2)
        goto bad;
    m  = PyTuple_GET_ITEM(mid, 0);
    e  = PyTuple_GET_ITEM(mid, 1);
    rm = PyTuple_GET_ITEM(rad, 0);
    re = PyTuple_GET_ITEM(rad, 1);
    if (PyLong_AsLong(e) == (long) -1 && PyErr_Occurred()) return -1;
    {
        fmpz_t ee, mm;
        fmpz_init(ee); fmpz_init(mm);
        if (fmpz_from_py(ee, e) != 0 || fmpz_from_py(mm, m) != 0) {
            fmpz_clear(ee); fmpz_clear(mm); return -1;
        }
        arf_set_fmpz_2exp(arb_midref(x), mm, ee);
        fmpz_clear(ee); fmpz_clear(mm);
    }
    rman = (ulong) PyLong_AsUnsignedLongMask(rm);
    if (PyErr_Occurred()) return -1;
    l = PyLong_AsLong(re);
    if (l == -1 && PyErr_Occurred()) return -1;
    rex = (slong) l;
    if (rman == 0) {
        mag_zero(arb_radref(x));
    } else {
        mag_set_ui_2exp_si(arb_radref(x), rman, rex);
    }
    (void) z;
    return 0;
bad:
    PyErr_SetString(PyExc_TypeError, "expected ((man,exp),(rman,rexp))");
    return -1;
}

/* arb -> ((man,exp),(rman,rexp))    (== kam.local.ballpack) */
static PyObject *
arb_to_py(const arb_t x)
{
    fmpz_t man, ex;
    PyObject *mid, *rad, *pm, *pe, *rm, *re, *out;
    ulong rman;
    slong rexp;
    mag_srcptr r = arb_radref(x);

    fmpz_init(man);
    fmpz_init(ex);
    {
        fmpz_t e2;
        fmpz_init(e2);
        arf_get_fmpz_2exp(man, e2, arb_midref(x));
        /* strip trailing zeros: arf.man_exp() gives the reduced form */
        while (!fmpz_is_zero(man) && fmpz_is_even(man)) {
            fmpz_fdiv_q_2exp(man, man, 1);
            fmpz_add_ui(e2, e2, 1);
        }
        fmpz_set(ex, e2);
        fmpz_clear(e2);
    }
    pm = py_from_fmpz(man);
    fmpz_clear(man);
    if (pm == NULL) { fmpz_clear(ex); return NULL; }
    pe = py_from_fmpz(ex);
    fmpz_clear(ex);
    if (pe == NULL) { Py_DECREF(pm); return NULL; }
    mid = PyTuple_Pack(2, pm, pe);
    Py_DECREF(pm); Py_DECREF(pe);
    if (mid == NULL) return NULL;
    rman = r->man;
    /* a mag stores man * 2^(exp - MAG_BITS) with a 30-bit mantissa;
       reduce to the odd mantissa arf.man_exp() reports */
    rexp = r->exp - MAG_BITS;
    while (rman != 0 && (rman % 2) == 0) { rman /= 2; rexp += 1; }
    if (rman == 0) rexp = 0;
    rm = PyLong_FromUnsignedLong((unsigned long) rman);
    if (rm == NULL) { Py_DECREF(mid); return NULL; }
    re = PyLong_FromLong((long) rexp);
    if (re == NULL) { Py_DECREF(mid); Py_DECREF(rm); return NULL; }
    rad = PyTuple_Pack(2, rm, re);
    Py_DECREF(rm); Py_DECREF(re);
    if (rad == NULL) { Py_DECREF(mid); return NULL; }
    out = PyTuple_Pack(2, mid, rad);
    Py_DECREF(mid); Py_DECREF(rad);
    return out;
}

/* acb -> ((re_mid),(re_rad),(im_mid),(im_rad)) packed with arb tuples */
static PyObject *
acb_to_py(const acb_t x)
{
    PyObject *re = arb_to_py(acb_realref(x));
    PyObject *im = arb_to_py(acb_imagref(x));
    PyObject *out;
    if (re == NULL) return NULL;
    if (im == NULL) { Py_DECREF(re); return NULL; }
    out = PyTuple_Pack(2, re, im);
    Py_DECREF(re); Py_DECREF(im);
    return out;
}

static int
acb_from_py(acb_t x, PyObject *o)
{
    if (!PyTuple_Check(o) || PyTuple_GET_SIZE(o) != 2) {
        PyErr_SetString(PyExc_TypeError, "expected (re_pack, im_pack)");
        return -1;
    }
    if (arb_from_py(acb_realref(x), PyTuple_GET_ITEM(o, 0)) != 0) return -1;
    if (arb_from_py(acb_imagref(x), PyTuple_GET_ITEM(o, 1)) != 0) return -1;
    return 0;
}

/* exact dyadic rational "a/b" -> arb */
static int
arb_from_qstr(arb_t x, const char *s)
{
    fmpq_t q;
    fmpq_init(q);
    if (fmpq_set_str(q, s, 10) != 0) {
        fmpq_clear(q);
        PyErr_SetString(PyExc_ValueError, "bad rational string");
        return -1;
    }
    arb_set_fmpq(x, q, g_prec);
    fmpq_clear(q);
    if (!arb_is_exact(x)) return reject("plan must be dyadic at working precision");
    return 0;
}

/* tm_cauchy.up(x): upper bound of |x| as a ball */
static void
up_arb(arb_t out, const arb_t x)
{
    mag_t m;
    mag_init(m);
    arb_get_mag(m, x);
    arb_zero(out);
    arb_add_error_mag(out, m);
    mag_clear(m);
}

/* tm_cauchy.symmetric(r) */
static void
symmetric_arb(arb_t out, const arb_t x)
{
    up_arb(out, x);
}

/* ---------------------------------------------- exact Python-ball wrappers */
/*
 * python-flint 0.9.0 stores an `arb` as PyObject header (16 bytes), a pointer to
 * the module context (8 bytes) and then the arb_struct itself, so the ball sits
 * at a fixed offset.  Rebuilding a ball through the public constructors always
 * rounds its radius up by up to one unit in the last place of a 30-bit
 * magnitude, which is enough to shift a step size downstream.  Allocating the
 * object here and copying the arb_struct in reproduces the value exactly.
 *
 * The offset is verified at import time (see layout_ok()); if it does not hold
 * the module reports it and the Python side falls back to the slow paths.
 */
static PyTypeObject *g_arb_type = NULL;
static PyTypeObject *g_acb_type = NULL;
static slong g_arb_off = 24;
static slong g_acb_off = 24;
static void *g_ctx_ptr = NULL;
static PyObject *g_probe = NULL;
static int g_layout_ok = 0;

static PyObject *
ball_new_arb(const arb_t src)
{
    PyObject *o = PyType_GenericAlloc(g_arb_type, 0);
    arb_ptr dst;
    if (o == NULL) return NULL;
    *(void **) (((char *) o) + 16) = g_ctx_ptr;
    dst = (arb_ptr) (((char *) o) + g_arb_off);
    arb_init(dst);
    arb_set(dst, src);
    return o;
}

static PyObject *
ball_new_acb(const acb_t src)
{
    PyObject *o = PyType_GenericAlloc(g_acb_type, 0);
    acb_ptr dst;
    if (o == NULL) return NULL;
    *(void **) (((char *) o) + 16) = g_ctx_ptr;
    dst = (acb_ptr) (((char *) o) + g_acb_off);
    acb_init(dst);
    acb_set(dst, src);
    return o;
}

static PyObject *
pack_list_ball_arb(arb_srcptr v, slong n)
{
    slong i;
    PyObject *L = PyList_New(n);
    if (L == NULL) return NULL;
    for (i = 0; i < n; i++) {
        PyObject *x = ball_new_arb(v + i);
        if (x == NULL) { Py_DECREF(L); return NULL; }
        PyList_SET_ITEM(L, i, x);
    }
    return L;
}

static PyObject *
pack_list_ball_acb(acb_srcptr v, slong n)
{
    slong i;
    PyObject *L = PyList_New(n);
    if (L == NULL) return NULL;
    for (i = 0; i < n; i++) {
        PyObject *x = ball_new_acb(v + i);
        if (x == NULL) { Py_DECREF(L); return NULL; }
        PyList_SET_ITEM(L, i, x);
    }
    return L;
}

static int
layout_probe(void)
{
    PyObject *o, *w = NULL;
    arb_t ref, back;
    int ok = 0;

    arb_init(ref);
    arb_init(back);
    o = PyObject_CallNoArgs((PyObject *) g_arb_type);
    if (o == NULL) goto done;
    g_ctx_ptr = *(void **) (((char *) o) + 16);
    g_probe = o;
    /* a fresh arb() is exactly zero: read it back through the offset */
    if (!arb_is_zero((arb_srcptr) (((char *) o) + g_arb_off))) goto done;
    /* write a value with a nonzero radius and read it back */
    arb_set_d(ref, 2.5);
    arb_add_error_2exp_si(ref, -80);
    w = ball_new_arb(ref);
    if (w == NULL) goto done;
    arb_set(back, (arb_srcptr) (((char *) w) + g_arb_off));
    ok = arf_equal(arb_midref(ref), arb_midref(back))
         && mag_equal(arb_radref(ref), arb_radref(back));
done:
    Py_XDECREF(w);
    PyErr_Clear();
    arb_clear(ref);
    arb_clear(back);
    return ok;
}

/* ------------------------------------------------------------- series core */

#define CAT2(a, b) a##b
#define CAT(a, b) CAT2(a, b)

#define S_T arb_t
#define S_SRC arb_srcptr
#define S_PTR arb_ptr
#define S_SET arb_set
#define S_ZERO arb_zero
#define S_ADD arb_add
#define S_SUB arb_sub
#define S_MUL arb_mul
#define S_DIV arb_div
#define S_DIV_SI arb_div_si
#define S_MUL_SI arb_mul_si
#define S_NEG arb_neg
#define S_SQRT arb_sqrt
#define S_INV arb_inv
#define S_SET_D arb_set_d
#define S_VEC_INIT _arb_vec_init
#define S_VEC_CLEAR _arb_vec_clear
#define S_FN(n) CAT(n, _arb)
#include "gen_series.inc"
#undef S_T
#undef S_SRC
#undef S_PTR
#undef S_SET
#undef S_ZERO
#undef S_ADD
#undef S_SUB
#undef S_MUL
#undef S_DIV
#undef S_DIV_SI
#undef S_MUL_SI
#undef S_NEG
#undef S_SQRT
#undef S_INV
#undef S_SET_D
#undef S_VEC_INIT
#undef S_VEC_CLEAR
#undef S_FN

static void
acb_inv1(acb_t y, const acb_t x, slong prec)
{
    acb_t one;
    acb_init(one);
    acb_one(one);
    acb_div(y, one, x, prec);
    acb_clear(one);
}

#define S_T acb_t
#define S_SRC acb_srcptr
#define S_PTR acb_ptr
#define S_SET acb_set
#define S_ZERO acb_zero
#define S_ADD acb_add
#define S_SUB acb_sub
#define S_MUL acb_mul
#define S_DIV acb_div
#define S_DIV_SI acb_div_si
#define S_MUL_SI acb_mul_si
#define S_NEG acb_neg
#define S_SQRT acb_sqrt
#define S_INV acb_inv1
#define S_SET_D acb_set_d
#define S_VEC_INIT _acb_vec_init
#define S_VEC_CLEAR _acb_vec_clear
#define S_FN(n) CAT(n, _acb)
#include "gen_series.inc"
#undef S_T
#undef S_SRC
#undef S_PTR
#undef S_SET
#undef S_ZERO
#undef S_ADD
#undef S_SUB
#undef S_MUL
#undef S_DIV
#undef S_DIV_SI
#undef S_MUL_SI
#undef S_NEG
#undef S_SQRT
#undef S_INV
#undef S_SET_D
#undef S_VEC_INIT
#undef S_VEC_CLEAR
#undef S_FN

/* ----------------------------------------------- spatial jet: Multi, deg 3 */

#define NMON 84

static int g_mon[NMON][3];
static int g_monlen[NMON];
static slong g_moff[4] = {0, 1, 7, 28};
static slong g_nmon[4] = {1, 6, 21, 56};
static slong g_keymap[1600];
static short g_mult[NMON][NMON];
static int g_ready = 0;

static slong
mkey(int len, int a, int b, int c)
{
    return (((len * 7) + a) * 7 + b) * 7 + c;
}

static void
init_tables(void)
{
    int i, j, d, a, b, c;
    slong idx;

    if (g_ready) return;
    for (i = 0; i < 1600; i++) g_keymap[i] = -1;
    idx = 0;
    /* degree 0 */
    for (i = 0; i < 3; i++) g_mon[idx][i] = 0;
    g_monlen[idx] = 0;
    g_keymap[mkey(0, 0, 0, 0)] = idx;
    idx++;
    /* degree 1 */
    for (a = 0; a < 6; a++) {
        g_mon[idx][0] = a; g_mon[idx][1] = 0; g_mon[idx][2] = 0;
        g_monlen[idx] = 1;
        g_keymap[mkey(1, a, 0, 0)] = idx;
        idx++;
    }
    /* degree 2 */
    for (a = 0; a < 6; a++)
        for (b = a; b < 6; b++) {
            g_mon[idx][0] = a; g_mon[idx][1] = b; g_mon[idx][2] = 0;
            g_monlen[idx] = 2;
            g_keymap[mkey(2, a, b, 0)] = idx;
            idx++;
        }
    /* degree 3 */
    for (a = 0; a < 6; a++)
        for (b = a; b < 6; b++)
            for (c = b; c < 6; c++) {
                g_mon[idx][0] = a; g_mon[idx][1] = b; g_mon[idx][2] = c;
                g_monlen[idx] = 3;
                g_keymap[mkey(3, a, b, c)] = idx;
                idx++;
            }
    /* product table */
    for (i = 0; i < NMON; i++)
        for (j = 0; j < NMON; j++) {
            int li = g_monlen[i], lj = g_monlen[j];
            int m[6], p = 0, q = 0, t = 0;
            if (li + lj > 3) { g_mult[i][j] = -1; continue; }
            while (p < li && q < lj) {
                if (g_mon[i][p] <= g_mon[j][q]) m[t++] = g_mon[i][p++];
                else m[t++] = g_mon[j][q++];
            }
            while (p < li) m[t++] = g_mon[i][p++];
            while (q < lj) m[t++] = g_mon[j][q++];
            g_mult[i][j] = (short) g_keymap[mkey(li + lj,
                        t > 0 ? m[0] : 0, t > 1 ? m[1] : 0, t > 2 ? m[2] : 0)];
            if (g_mult[i][j] < 0) {
                PyErr_SetString(PyExc_RuntimeError, "bad monomial table");
                return;
            }
        }
    g_ready = 1;
}

/* a Multi is NMON arb_poly, indexed by monomial */
typedef arb_poly_struct *MP;

static void
mp_init_pool(MP pool, slong n)
{
    slong i;
    for (i = 0; i < n * NMON; i++) arb_poly_init(pool + i);
}

static void
mp_clear_pool(MP pool, slong n)
{
    slong i;
    for (i = 0; i < n * NMON; i++) arb_poly_clear(pool + i);
}

static void
mp_zero(MP A)
{
    int k;
    for (k = 0; k < NMON; k++) arb_poly_zero(A + k);
}

static void
mp_copy(MP R, MP A)
{
    int k;
    for (k = 0; k < NMON; k++) arb_poly_set(R + k, A + k);
}

/* R = A * B truncated at spatial degree d and time cap N */
static void
mp_mul(MP R, MP A, MP B, slong d, slong N)
{
    slong k, j, a, b;
    arb_poly_t t;
    arb_poly_init(t);
    mp_zero(R);
    for (k = 0; k <= d && k <= 3; k++)
        for (j = 0; j <= k; j++) {
            if (j > 3 || k - j > 3) continue;
            for (a = 0; a < g_nmon[j]; a++) {
                slong ia = g_moff[j] + a;
                if (arb_poly_is_zero(A + ia)) continue;
                for (b = 0; b < g_nmon[k - j]; b++) {
                    slong ib = g_moff[k - j] + b;
                    slong out;
                    if (arb_poly_is_zero(B + ib)) continue;
                    out = g_mult[ia][ib];
                    if (out < 0) continue;
                    arb_poly_mullow(t, A + ia, B + ib, N, g_prec);
                    arb_poly_add(R + out, R + out, t, g_prec);
                }
            }
        }
    arb_poly_clear(t);
}

static void
mp_add(MP R, MP A, MP B)
{
    int k;
    for (k = 0; k < NMON; k++)
        arb_poly_add(R + k, A + k, B + k, g_prec);
}

static void
mp_sub(MP R, MP A, MP B)
{
    int k;
    for (k = 0; k < NMON; k++)
        arb_poly_sub(R + k, A + k, B + k, g_prec);
}

static void
mp_neg(MP R, MP A)
{
    int k;
    for (k = 0; k < NMON; k++) arb_poly_neg(R + k, A + k);
}

static void
mp_scale_si(MP R, MP A, slong c)
{
    int k;
    for (k = 0; k < NMON; k++)
        arb_poly_scalar_mul_si(R + k, A + k, c, g_prec);
}

/* divide every coefficient by an integer (arb_series / int) */
static void
poly_div_si(arb_poly_t res, const arb_poly_t p, slong c)
{
    slong i, len = arb_poly_length(p);
    arb_poly_fit_length(res, len);
    for (i = 0; i < len; i++) {
        arb_div_si(res->coeffs + i, p->coeffs + i, c, g_prec);
    }
    _arb_poly_set_length(res, len);
    _arb_poly_normalise(res);
}

static void
mp_scale_si_div(MP R, MP A, slong c)
{
    int k;
    for (k = 0; k < NMON; k++) poly_div_si(R + k, A + k, c);
}

/*
 * R = A**k as a truncated series, by the Euler identity used in
 * kam.local.Multi.power.  kmode == -1 -> k = -1, kmode == -2 -> k = -3/2.
 */
static void
mp_power(MP R, MP A, int kmode, slong d, slong N, MP U, MP acc, MP prod)
{
    slong m, j, a, b;
    arb_poly_t inv, rs, t, cf;
    arb_t c;

    arb_poly_init(inv); arb_poly_init(rs); arb_poly_init(t); arb_poly_init(cf);
    arb_init(c);
    mp_zero(R);
    mp_zero(U);
    mp_zero(acc);
    arb_poly_inv_series(inv, A + 0, N, g_prec);
    if (kmode == -1) {
        arb_poly_set(R + 0, inv);
        arb_poly_set(U + 0, inv);
    } else {
        arb_poly_rsqrt_series(rs, A + 0, N, g_prec);
        arb_poly_mullow(t, inv, rs, N, g_prec);
        arb_poly_set(R + 0, t);
        arb_poly_set(U + 0, t);
    }
    for (m = 1; m <= d; m++) {
        mp_zero(acc);
        for (j = 1; j <= m; j++) {
            if (j > 3 || m - j > 3) continue;
            /* factor (k+1)*j - m */
            if (kmode == -1) {
                slong ci = -m;
                for (a = 0; a < g_nmon[j]; a++) {
                    slong ia = g_moff[j] + a;
                    if (arb_poly_is_zero(A + ia)) continue;
                    for (b = 0; b < g_nmon[m - j]; b++) {
                        slong ib = g_moff[m - j] + b;
                        slong out;
                        if (arb_poly_is_zero(U + ib)) continue;
                        out = g_mult[ia][ib];
                        if (out < 0) continue;
                        arb_poly_mullow(prod + out, A + ia, U + ib, N, g_prec);
                        arb_poly_scalar_mul_si(t, prod + out, ci, g_prec);
                        arb_poly_add(acc + out, acc + out, t, g_prec);
                    }
                }
            } else {
                arb_set_d(c, -0.5);
                arb_mul_si(c, c, j, g_prec);       /* (k+1) = -1/2 */
                arb_sub_si(c, c, m, g_prec);
                for (a = 0; a < g_nmon[j]; a++) {
                    slong ia = g_moff[j] + a;
                    if (arb_poly_is_zero(A + ia)) continue;
                    for (b = 0; b < g_nmon[m - j]; b++) {
                        slong ib = g_moff[m - j] + b;
                        slong out;
                        if (arb_poly_is_zero(U + ib)) continue;
                        out = g_mult[ia][ib];
                        if (out < 0) continue;
                        arb_poly_mullow(prod + out, A + ia, U + ib, N, g_prec);
                        arb_poly_scalar_mul(t, prod + out, c, g_prec);
                        arb_poly_add(acc + out, acc + out, t, g_prec);
                    }
                }
            }
        }
        /* u[m] = acc * inv / m */
        for (a = 0; a < g_nmon[m]; a++) {
            slong ia = g_moff[m] + a;
            arb_poly_mullow(t, acc + ia, inv, N, g_prec);
            poly_div_si(U + ia, t, m);
        }
    }
    mp_copy(R, U);
    arb_poly_clear(inv); arb_poly_clear(rs); arb_poly_clear(t); arb_poly_clear(cf);
    arb_clear(c);
}

/* nonlinear(X) of kam.local, with every product truncated at degree d, cap N */
static void
mp_nonlinear(MP out6, MP X6, slong d, slong N, MP w)
{
    MP a = X6 + 0 * NMON, b = X6 + 1 * NMON, c = X6 + 2 * NMON,
       l = X6 + 3 * NMON, m = X6 + 4 * NMON, n = X6 + 5 * NMON;
    MP i_ = w + 0 * NMON, bb = w + 1 * NMON, cc = w + 2 * NMON,
       s2 = w + 3 * NMON, r = w + 4 * NMON, dd = w + 5 * NMON,
       dd2 = w + 6 * NMON, u2 = w + 7 * NMON, up = w + 8 * NMON,
       S = w + 9 * NMON, t1 = w + 10 * NMON, t2 = w + 11 * NMON,
       t3 = w + 12 * NMON, t4 = w + 13 * NMON, W = w + 14 * NMON,
       s0 = w + 15 * NMON, s1 = w + 16 * NMON;

    /* i = a^-1 ; r = (b^2 + c^2)^(-3/2) ; u = ((a-b)^2 + c^2)^(-3/2) */
    mp_power(i_, a, -1, d, N, t1, t2, t3);
    mp_mul(bb, b, b, d, N);
    mp_mul(cc, c, c, d, N);
    mp_add(s2, bb, cc);
    mp_power(r, s2, -2, d, N, t1, t2, t3);
    mp_sub(dd, a, b);
    mp_mul(dd2, dd, dd, d, N);
    mp_add(u2, dd2, cc);
    mp_power(up, u2, -2, d, N, t1, t2, t3);
    /* S = b n - c m ; W = n i - 2 S i i */
    mp_mul(t1, b, n, d, N);
    mp_mul(t2, c, m, d, N);
    mp_sub(S, t1, t2);
    mp_mul(t1, n, i_, d, N);
    mp_scale_si(t2, S, 2);
    mp_mul(t3, t2, i_, d, N);
    mp_mul(t4, t3, i_, d, N);
    mp_sub(W, t1, t4);
    /* out[0] = 2 l + m */
    mp_scale_si(s0, l, 2);
    mp_add(out6 + 0 * NMON, s0, m);
    /* out[1] = 2 m + l + c W */
    mp_scale_si(s0, m, 2);
    mp_add(s1, s0, l);
    mp_mul(s0, c, W, d, N);
    mp_add(out6 + 1 * NMON, s1, s0);
    /* out[2] = 2 n - S i - b W */
    mp_mul(s0, S, i_, d, N);
    mp_scale_si(s1, n, 2);
    mp_sub(s0, s1, s0);
    mp_mul(s1, b, W, d, N);
    mp_sub(out6 + 2 * NMON, s0, s1);
    /* out[3] = -S i W - i i - (a-b) u */
    mp_neg(s0, S);
    mp_mul(s1, s0, i_, d, N);
    mp_mul(s0, s1, W, d, N);
    mp_mul(s1, i_, i_, d, N);
    mp_sub(s0, s0, s1);
    mp_mul(s1, dd, up, d, N);
    mp_sub(out6 + 3 * NMON, s0, s1);
    /* out[4] = n W - b r + (a-b) u */
    mp_mul(s0, n, W, d, N);
    mp_mul(s1, b, r, d, N);
    mp_sub(s0, s0, s1);
    mp_mul(s1, dd, up, d, N);
    mp_add(out6 + 4 * NMON, s0, s1);
    /* out[5] = -m W - c r - c u */
    mp_neg(s0, m);
    mp_mul(s1, s0, W, d, N);
    mp_mul(s0, c, r, d, N);
    mp_sub(s1, s1, s0);
    mp_mul(s0, c, up, d, N);
    mp_sub(out6 + 5 * NMON, s1, s0);
}

/*
 * fixed(): the fixed-time spatial jet of kam.local.  BY holds the six
 * coefficient lists of the C0 series built at the box centre; the result is,
 * per spatial degree, the 6 x ncols matrix of jet coefficients (row major).
 */
static PyObject *
py_fixed(PyObject *self, PyObject *args)
{
    PyObject *BY, *hobj, *bobj = Py_None, *sobj = Py_None;
    long Nl, degl, mode = 0;
    arb_ptr binfl = NULL;
    arb_t space;
    int inflate = 0;
    slong N, deg, d, k, j, i, mm, ncol, nent;
    arb_t h;
    MP X = NULL, pool = NULL, G = NULL;
    arb_mat_struct *A = NULL, *Gm = NULL, *Y = NULL;
    arb_mat_t w, tmp;
    PyObject *res = NULL;

    if (!PyArg_ParseTuple(args, "OOll|OOl", &BY, &hobj, &Nl, &degl,
                          &bobj, &sobj, &mode))
        return NULL;
    N = (slong) Nl; deg = (slong) degl;
    if (N < 2 || deg < 1 || deg > 3) {
        PyErr_SetString(PyExc_ValueError, "N/deg out of range");
        return NULL;
    }
    init_tables();
    if (PyErr_Occurred()) return NULL;
    if (!PyList_Check(BY) || PyList_GET_SIZE(BY) != 6) {
        PyErr_SetString(PyExc_TypeError, "BY must be six lists");
        return NULL;
    }
    arb_init(h);
    arb_init(space);
    if (arb_from_py(h, hobj) != 0) { arb_clear(h); arb_clear(space); return NULL; }
    if (bobj != Py_None && sobj != Py_None) {
        if (!PyList_Check(bobj) || PyList_GET_SIZE(bobj) != 6) {
            PyErr_SetString(PyExc_TypeError, "b must be six packed values");
            arb_clear(h); arb_clear(space);
            return NULL;
        }
        binfl = _arb_vec_init(6);
        for (i = 0; i < 6; i++)
            if (arb_from_py(binfl + i, PyList_GET_ITEM(bobj, i)) != 0) {
                _arb_vec_clear(binfl, 6); arb_clear(h); arb_clear(space);
                return NULL;
            }
        if (arb_from_py(space, sobj) != 0) {
            _arb_vec_clear(binfl, 6); arb_clear(h); arb_clear(space);
            return NULL;
        }
        inflate = 1;
    }

    X = flint_malloc(6 * NMON * sizeof(arb_poly_struct));
    mp_init_pool(X, 6);
    pool = flint_malloc(24 * NMON * sizeof(arb_poly_struct));
    mp_init_pool(pool, 24);
    G = pool + 17 * NMON;

    for (i = 0; i < 6; i++) {
        PyObject *ys = PyList_GET_ITEM(BY, i);
        arb_t v;
        if (!PyList_Check(ys) || PyList_GET_SIZE(ys) != N) {
            PyErr_SetString(PyExc_TypeError, "BY[i] must be a list of length N");
            goto done;
        }
        arb_init(v);
        for (k = 0; k < N; k++) {
            if (arb_from_py(v, PyList_GET_ITEM(ys, k)) != 0) { arb_clear(v); goto done; }
            arb_poly_set_coeff_arb(X + i * NMON + 0, k, v);
        }
        arb_clear(v);
    }

    A = flint_malloc((N - 1) * sizeof(arb_mat_struct));
    for (k = 0; k < N - 1; k++) arb_mat_init(A + k, 6, 6);
    Y = flint_malloc(N * sizeof(arb_mat_struct));
    res = PyList_New(deg);
    if (res == NULL) goto done;

    for (d = 1; d <= deg; d++) {
        ncol = g_nmon[d];
        arb_mat_init(w, 6, ncol);
        arb_mat_init(tmp, 6, ncol);
        if (d == 1) {
            arb_t one;
            arb_init(one);
            arb_one(one);
            for (i = 0; i < 6; i++)
                arb_poly_set_coeff_arb(X + i * NMON + g_moff[1] + i, 0, one);
            arb_clear(one);
        }
        mp_nonlinear(G, X, d, N, pool);
        /* coefficient matrices of the forcing */
        Gm = flint_malloc((N - 1) * sizeof(arb_mat_struct));
        for (k = 0; k < N - 1; k++) {
            arb_mat_init(Gm + k, 6, ncol);
            for (i = 0; i < 6; i++)
                for (mm = 0; mm < ncol; mm++)
                    arb_poly_get_coeff_arb(arb_mat_entry(Gm + k, i, mm),
                            G + i * NMON + g_moff[d] + mm, k);
        }
        if (d == 1) {
            for (k = 0; k < N - 1; k++) arb_mat_set(A + k, Gm + k);
        }
        for (k = 0; k < N; k++) arb_mat_init(Y + k, 6, ncol);
        if (d == 1) arb_mat_one(Y + 0);
        for (k = 0; k < N - 1; k++) {
            arb_mat_set(w, (d == 1) ? (A + k) : (Gm + k));
            for (j = 0; j < k; j++) {
                arb_mat_mul(tmp, A + j, Y + (k - j), g_prec);
                arb_mat_add(w, w, tmp, g_prec);
            }
            arb_mat_scalar_div_si(Y + (k + 1), w, k + 1, g_prec);
        }
        if (d < deg) {
            arb_t v;
            arb_init(v);
            for (i = 0; i < 6; i++)
                for (mm = 0; mm < ncol; mm++) {
                    MP p = X + i * NMON + g_moff[d] + mm;
                    arb_poly_zero(p);
                    for (k = 0; k < N; k++)
                        arb_poly_set_coeff_arb(p, k, arb_mat_entry(Y + k, i, mm));
                }
            arb_clear(v);
        }
        /* Horner evaluation at t = h */
        arb_mat_set(w, Y + (N - 1));
        for (k = N - 2; k >= 0; k--) {
            arb_mat_scalar_mul_arb(tmp, w, h, g_prec);
            arb_mat_add(w, tmp, Y + k, g_prec);
        }
        if (inflate) {
            /* kam.local.inflate: add symmetric(b_i / space**d) to every entry */
            arb_t sd, t, err;
            arb_init(sd); arb_init(t); arb_init(err);
            arb_pow_ui(sd, space, (ulong) d, g_prec);
            for (i = 0; i < 6; i++) {
                mag_t m;
                mag_init(m);
                arb_div(t, binfl + i, sd, g_prec);
                arb_get_mag(m, t);
                arb_zero(err);
                arb_add_error_mag(err, m);          /* symmetric(b_i / s**d) */
                for (mm = 0; mm < ncol; mm++) {
                    arb_add(arb_mat_entry(w, i, mm),
                            arb_mat_entry(w, i, mm), err, g_prec);
                }
                mag_clear(m);
            }
            arb_clear(sd); arb_clear(t); arb_clear(err);
        }
        nent = 6 * ncol;
        {
            PyObject *layer = PyList_New(nent);
            slong t2 = 0;
            if (layer == NULL) {
                for (k = 0; k < N; k++) arb_mat_clear(Y + k);
                for (k = 0; k < N - 1; k++) arb_mat_clear(Gm + k);
                flint_free(Gm); Gm = NULL;
                arb_mat_clear(w); arb_mat_clear(tmp);
                goto done;
            }
            for (i = 0; i < 6; i++)
                for (mm = 0; mm < ncol; mm++) {
                    PyObject *v = (mode && g_layout_ok)
                        ? ball_new_arb(arb_mat_entry(w, i, mm))
                        : arb_to_py(arb_mat_entry(w, i, mm));
                    if (v == NULL) {
                        Py_DECREF(layer);
                        for (k = 0; k < N; k++) arb_mat_clear(Y + k);
                        for (k = 0; k < N - 1; k++) arb_mat_clear(Gm + k);
                        flint_free(Gm); Gm = NULL;
                        arb_mat_clear(w); arb_mat_clear(tmp);
                        goto done;
                    }
                    PyList_SET_ITEM(layer, t2++, v);
                }
            PyList_SET_ITEM(res, d - 1, layer);
        }
        for (k = 0; k < N; k++) arb_mat_clear(Y + k);
        for (k = 0; k < N - 1; k++) arb_mat_clear(Gm + k);
        flint_free(Gm); Gm = NULL;
        arb_mat_clear(w); arb_mat_clear(tmp);
    }

done:
    if (PyErr_Occurred()) { Py_XDECREF(res); res = NULL; }
    if (Y) { flint_free(Y); }         /* mats already cleared per degree */
    if (A) { for (k = 0; k < N - 1; k++) arb_mat_clear(A + k); flint_free(A); }
    if (pool) { mp_clear_pool(pool, 24); flint_free(pool); }
    if (X) { mp_clear_pool(X, 6); flint_free(X); }
    if (binfl) _arb_vec_clear(binfl, 6);
    arb_clear(space);
    arb_clear(h);
    return res;
}

/* ------------------------------------------------------------ module glue */

static PyObject *
pack_list_arb(arb_srcptr v, slong n)
{
    slong i;
    PyObject *L = PyList_New(n);
    if (L == NULL) return NULL;
    for (i = 0; i < n; i++) {
        PyObject *x = arb_to_py(v + i);
        if (x == NULL) { Py_DECREF(L); return NULL; }
        PyList_SET_ITEM(L, i, x);
    }
    return L;
}

static PyObject *
pack_list_acb(acb_srcptr v, slong n)
{
    slong i;
    PyObject *L = PyList_New(n);
    if (L == NULL) return NULL;
    for (i = 0; i < n; i++) {
        PyObject *x = acb_to_py(v + i);
        if (x == NULL) { Py_DECREF(L); return NULL; }
        PyList_SET_ITEM(L, i, x);
    }
    return L;
}

static int
dict_set_new(PyObject *d, const char *k, PyObject *v)
{
    if (v == NULL) return -1;
    if (PyDict_SetItemString(d, k, v) != 0) { Py_DECREF(v); return -1; }
    Py_DECREF(v);
    return 0;
}

/* debug: forcing matrices of the fixed-time recurrence, one list per degree */
static PyObject *
py_series_build(PyObject *self, PyObject *args)
{
    PyObject *Y0, *out = NULL, *YL = NULL;
    long Nl;
    slong N, i;
    arb_ptr y0 = NULL;
    Serc_arb s;
    int have = 0;

    if (!PyArg_ParseTuple(args, "Ol", &Y0, &Nl)) return NULL;
    N = (slong) Nl;
    if (N < 1) { PyErr_SetString(PyExc_ValueError, "N"); return NULL; }
    if (!PyList_Check(Y0) || PyList_GET_SIZE(Y0) != 6) {
        PyErr_SetString(PyExc_TypeError, "six initial values required");
        return NULL;
    }
    y0 = _arb_vec_init(6);
    for (i = 0; i < 6; i++)
        if (arb_from_py(y0 + i, PyList_GET_ITEM(Y0, i)) != 0) goto done;
    ser_alloc_arb(&s, N);
    have = 1;
    ser_build_arb(&s, y0);
    out = PyDict_New();
    if (out == NULL) goto done;
    YL = PyList_New(6);
    if (YL == NULL) goto done;
    for (i = 0; i < 6; i++) {
        PyObject *p = pack_list_ball_arb(s.Y[i], N);
        if (p == NULL) goto done;
        PyList_SET_ITEM(YL, i, p);
    }
    if (PyDict_SetItemString(out, "Y", YL) != 0) goto done;
    if (dict_set_new(out, "iq1", pack_list_ball_arb(s.iq1, N - 1)) != 0) goto done;
    if (dict_set_new(out, "r3i", pack_list_ball_arb(s.r3i, N - 1)) != 0) goto done;
    if (dict_set_new(out, "u3i", pack_list_ball_arb(s.u3i, N - 1)) != 0) goto done;

done:
    if (PyErr_Occurred()) { Py_XDECREF(out); out = NULL; }
    Py_XDECREF(YL);
    if (have) ser_clear_arb(&s);
    _arb_vec_clear(y0, 6);
    return out;
}

static PyObject *
py_series_build_acb(PyObject *self, PyObject *args)
{
    PyObject *Y0, *out = NULL, *YL = NULL;
    long Nl;
    slong N, i;
    acb_ptr y0 = NULL;
    Serc_acb s;
    int have = 0;

    if (!PyArg_ParseTuple(args, "Ol", &Y0, &Nl)) return NULL;
    N = (slong) Nl;
    if (N < 1) { PyErr_SetString(PyExc_ValueError, "N"); return NULL; }
    if (!PyList_Check(Y0) || PyList_GET_SIZE(Y0) != 6) {
        PyErr_SetString(PyExc_TypeError, "six initial values required");
        return NULL;
    }
    y0 = _acb_vec_init(6);
    for (i = 0; i < 6; i++)
        if (acb_from_py(y0 + i, PyList_GET_ITEM(Y0, i)) != 0) goto done;
    ser_alloc_acb(&s, N);
    have = 1;
    ser_build_acb(&s, y0);
    out = PyDict_New();
    if (out == NULL) goto done;
    YL = PyList_New(6);
    if (YL == NULL) goto done;
    for (i = 0; i < 6; i++) {
        PyObject *p = pack_list_ball_acb(s.Y[i], N);
        if (p == NULL) goto done;
        PyList_SET_ITEM(YL, i, p);
    }
    if (PyDict_SetItemString(out, "Y", YL) != 0) goto done;
    if (dict_set_new(out, "iq1", pack_list_ball_acb(s.iq1, N - 1)) != 0) goto done;
    if (dict_set_new(out, "r3i", pack_list_ball_acb(s.r3i, N - 1)) != 0) goto done;
    if (dict_set_new(out, "u3i", pack_list_ball_acb(s.u3i, N - 1)) != 0) goto done;

done:
    if (PyErr_Occurred()) { Py_XDECREF(out); out = NULL; }
    Py_XDECREF(YL);
    if (have) ser_clear_acb(&s);
    _acb_vec_clear(y0, 6);
    return out;
}

static PyObject *
py_set_prec(PyObject *self, PyObject *args)
{
    long p;
    if (!PyArg_ParseTuple(args, "l", &p)) return NULL;
    g_prec = (slong) p;
    Py_RETURN_NONE;
}

static PyObject *
py_fixed_balls(PyObject *self, PyObject *args)
{
    PyObject *BY, *h, *seq, *res;
    long N, deg;
    if (!PyArg_ParseTuple(args, "OOll", &BY, &h, &N, &deg)) return NULL;
    seq = Py_BuildValue("(OOllOOi)", BY, h, N, deg, Py_None, Py_None, 1);
    if (seq == NULL) return NULL;
    res = py_fixed(self, seq);
    Py_DECREF(seq);
    return res;
}

static PyObject *
py_fixed_packed(PyObject *self, PyObject *args)
{
    PyObject *BY, *h, *b, *s, *seq, *res;
    long N, deg;
    if (!PyArg_ParseTuple(args, "OOllOO", &BY, &h, &N, &deg, &b, &s)) return NULL;
    seq = Py_BuildValue("(OOllOOi)", BY, h, N, deg, b, s, 0);
    if (seq == NULL) return NULL;
    res = py_fixed(self, seq);
    Py_DECREF(seq);
    return res;
}

static PyMethodDef methods[] = {
    {"fixed", py_fixed_balls, METH_VARARGS, "fixed-time spatial jet as arb objects"},
    {"fixed_packed", py_fixed_packed, METH_VARARGS, "inflated jet, packed for the cache"},
    {"series_build", py_series_build, METH_VARARGS, "coefficient recurrence (arb)"},
    {"series_build_acb", py_series_build_acb, METH_VARARGS, "coefficient recurrence (acb)"},
    {"set_prec", py_set_prec, METH_VARARGS, "set working precision"},
    {NULL, NULL, 0, NULL}
};

static struct PyModuleDef moduledef = {
    PyModuleDef_HEAD_INIT, "_fast", "FLINT C acceleration for the HHT6 pipeline",
    -1, methods, NULL, NULL, NULL, NULL
};

PyMODINIT_FUNC
PyInit__fast(void)
{
    PyObject *m = PyModule_Create(&moduledef);
    PyObject *exc;
    if (m == NULL) return NULL;
    {
        PyObject *flint = PyImport_ImportModule("flint");
        if (flint != NULL) {
            PyObject *arbc = PyObject_GetAttrString(flint, "arb");
            PyObject *acbc = PyObject_GetAttrString(flint, "acb");
            if (arbc != NULL && PyType_Check(arbc)) {
                g_arb_type = (PyTypeObject *) arbc;
                Py_INCREF(g_arb_type);
            }
            if (acbc != NULL && PyType_Check(acbc)) {
                g_acb_type = (PyTypeObject *) acbc;
                Py_INCREF(g_acb_type);
            }
            Py_XDECREF(arbc);
            Py_XDECREF(acbc);
            Py_DECREF(flint);
        }
        if (PyErr_Occurred()) PyErr_Clear();
        g_layout_ok = (g_arb_type != NULL && g_acb_type != NULL) ? layout_probe() : 0;
        PyModule_AddIntConstant(m, "layout_ok", g_layout_ok);
        PyModule_AddIntConstant(m, "arb_offset", (long) g_arb_off);
    }
    exc = PyErr_NewException("_fast.Rejected", PyExc_ArithmeticError, NULL);
    if (exc == NULL) { Py_DECREF(m); return NULL; }
    Py_INCREF(exc);
    g_rejected = exc;
    PyModule_AddObject(m, "Rejected", exc);
    return m;
}
