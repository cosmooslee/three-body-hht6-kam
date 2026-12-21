/*
 * _fast8d.c -- C acceleration core for the 3D SO(3)-reduced 8D three-body
 *              chart engine (three_d_pilot -> three_d_c_engine).
 *
 * Same scheme as fast_engine/kam/_fast.c: the extension links against the
 * libflint that python-flint has already mapped into the process and performs
 * the same FLINT calls as the Python engine, so the arithmetic backend and
 * rounding are identical.
 *
 * Exports:
 *   set_prec(p)
 *   series_ext_arb(y0_packed[8], fr_packed[17], N)  -> 17 x N arb balls
 *   series_ext_acb(y0_packed[8] (re,im), fr, N)     -> 17 x N acb balls
 *   fixed8(...)                                     -> spatial 3-jet
 *   ...
 */
#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include "flint.h"
#include "arf.h"
#include "arb.h"
#include "acb.h"
#include "mag.h"
#include "arb_poly.h"
#include "acb_poly.h"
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

/* ((mid_man, mid_exp), (rad_man, rad_exp)) -> arb */
static int
arb_from_py(arb_t x, PyObject *o)
{
    PyObject *mid, *rad, *m, *e, *rm, *re;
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
    return 0;
bad:
    PyErr_SetString(PyExc_TypeError, "expected ((man,exp),(rman,rexp))");
    return -1;
}

/* arb -> ((man,exp),(rman,rexp)) */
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

/* ---------------------------------------------------- python arb/acb objects */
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
    if (!arb_is_zero((arb_srcptr) (((char *) o) + g_arb_off))) goto done;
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

/* ------------------------------------------------------------------ frame */
typedef struct
{
    arb_t m1, m2, m3;
    arb_t mu12, mu3, c13, c23;
    arb_t mu;
    arb_t f1[3], f2[3], f3[3];
    /* derived (rounded once at working precision, as in the Python exprs) */
    arb_t m1m2, m1m3, m2m3;
    arb_t mu12mu3, mu3mu12, mu2;
} Fr;

static void
fr_init(Fr *fr)
{
    int i;
    arb_init(fr->m1); arb_init(fr->m2); arb_init(fr->m3);
    arb_init(fr->mu12); arb_init(fr->mu3); arb_init(fr->c13); arb_init(fr->c23);
    arb_init(fr->mu);
    for (i = 0; i < 3; i++) { arb_init(fr->f1[i]); arb_init(fr->f2[i]); arb_init(fr->f3[i]); }
    arb_init(fr->m1m2); arb_init(fr->m1m3); arb_init(fr->m2m3);
    arb_init(fr->mu12mu3); arb_init(fr->mu3mu12); arb_init(fr->mu2);
}

static void
fr_clear(Fr *fr)
{
    int i;
    arb_clear(fr->m1); arb_clear(fr->m2); arb_clear(fr->m3);
    arb_clear(fr->mu12); arb_clear(fr->mu3); arb_clear(fr->c13); arb_clear(fr->c23);
    arb_clear(fr->mu);
    for (i = 0; i < 3; i++) { arb_clear(fr->f1[i]); arb_clear(fr->f2[i]); arb_clear(fr->f3[i]); }
    arb_clear(fr->m1m2); arb_clear(fr->m1m3); arb_clear(fr->m2m3);
    arb_clear(fr->mu12mu3); arb_clear(fr->mu3mu12); arb_clear(fr->mu2);
}

/* fr_py: list of 17 packed arbs:
   0 m1, 1 m2, 2 m3, 3 mu12, 4 mu3, 5 c13, 6 c23, 7 mu,
   8..10 f1, 11..13 f2, 14..16 f3  */
static int
fr_from_py(Fr *fr, PyObject *lst)
{
    arb_struct *dst[17];
    int i;
    if (!PyList_Check(lst) || PyList_GET_SIZE(lst) != 17) {
        PyErr_SetString(PyExc_TypeError, "fr must be a list of 17 packed arb");
        return -1;
    }
    dst[0] = fr->m1 + 0; dst[1] = fr->m2 + 0; dst[2] = fr->m3 + 0;
    dst[3] = fr->mu12 + 0; dst[4] = fr->mu3 + 0; dst[5] = fr->c13 + 0; dst[6] = fr->c23 + 0;
    dst[7] = fr->mu + 0;
    for (i = 0; i < 3; i++) { dst[8 + i] = fr->f1[i] + 0; dst[11 + i] = fr->f2[i] + 0; dst[14 + i] = fr->f3[i] + 0; }
    for (i = 0; i < 17; i++)
        if (arb_from_py(dst[i], PyList_GET_ITEM(lst, i)) != 0) return -1;
    arb_mul(fr->m1m2, fr->m1, fr->m2, g_prec);
    arb_mul(fr->m1m3, fr->m1, fr->m3, g_prec);
    arb_mul(fr->m2m3, fr->m2, fr->m3, g_prec);
    arb_mul(fr->mu12mu3, fr->mu12, fr->mu3, g_prec);
    arb_mul(fr->mu3mu12, fr->mu3, fr->mu12, g_prec);
    arb_mul(fr->mu2, fr->mu, fr->mu, g_prec);
    return 0;
}

/* ------------------------------------------------------------- base helpers */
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


/* ======================================================== series_ext (arb/acb) */
#define SER_ARB
#include "vf8_ext.inc"
#undef SER_ARB
#undef SP
#undef SP_TYPE
#undef S_ZERO
#undef S_SET
#undef S_ADD
#undef S_SUB
#undef S_MUL
#undef S_NEG
#undef S_SMUL
#undef S_SDIV
#undef S_SMUL_SI
#undef S_INV
#undef S_RSQRT
#undef S_SQRT
#undef S_SINCOS
#undef S_COEFF_DIV_SI
#undef S_COEFF_ADD
#undef S_COEFF_SET_UI
#undef S_COEFF_IS_ZERO
#undef S_COEFF_ABS_UPPER
#undef S_FN

#define SER_ACB
#include "vf8_ext.inc"
#undef SER_ACB
#undef SP
#undef SP_TYPE
#undef S_ZERO
#undef S_SET
#undef S_ADD
#undef S_SUB
#undef S_MUL
#undef S_NEG
#undef S_INV
#undef S_RSQRT
#undef S_SQRT
#undef S_SINCOS
#undef S_COEFF_DIV_SI
#undef S_COEFF_ADD
#undef S_COEFF_SET_UI
#undef S_COEFF_IS_ZERO
#undef S_COEFF_ABS_UPPER
#undef S_FN

/* ---------------------------------------------------------------- init_ext */
static void
init_ext_arb(arb_ptr Y0, const arb_struct *y, const Fr *fr)
{
    arb_srcptr a = y + 0, b = y + 1, c = y + 2, pa = y + 3, pb = y + 4, pc = y + 5, z = y + 6, ph = y + 7;
    arb_t t, t2, t3, s13, s23;
    int k;
    for (k = 0; k < 17; k++) arb_init(Y0 + k);
    arb_init(t); arb_init(t2); arb_init(t3); arb_init(s13); arb_init(s23);
    for (k = 0; k < 8; k++) arb_set(Y0 + k, y + k);
    /* I33 = mu12*a*a + mu3*(b*b + c*c) */
    arb_mul(t, a, fr->mu12, g_prec); arb_mul(t, t, a, g_prec);
    arb_mul(t2, b, b, g_prec); arb_mul(t3, c, c, g_prec);
    arb_add(t2, t2, t3, g_prec); arb_mul(t2, t2, fr->mu3, g_prec);
    arb_add(t, t, t2, g_prec);
    arb_inv(Y0 + 10, t, g_prec);
    arb_inv(Y0 + 8, a, g_prec);
    arb_inv(Y0 + 9, c, g_prec);
    /* s13 = (c13*a - b)^2 + c*c */
    arb_mul(t, a, fr->c13, g_prec); arb_sub(t, t, b, g_prec);
    arb_mul(s13, t, t, g_prec); arb_mul(t2, c, c, g_prec); arb_add(s13, s13, t2, g_prec);
    arb_mul(t, a, fr->c23, g_prec); arb_add(t, t, b, g_prec);
    arb_mul(s23, t, t, g_prec); arb_add(s23, s23, t2, g_prec);
    arb_sqrt(t, s13, g_prec); arb_inv(Y0 + 11, t, g_prec);
    arb_sqrt(t, s23, g_prec); arb_inv(Y0 + 12, t, g_prec);
    /* r = sqrt(mu*mu - z*z) */
    arb_mul(t, z, z, g_prec); arb_sub(t, fr->mu2, t, g_prec);
    arb_sqrt(Y0 + 13, t, g_prec);
    arb_inv(Y0 + 14, Y0 + 13, g_prec);
    arb_sin(Y0 + 15, ph, g_prec);
    arb_cos(Y0 + 16, ph, g_prec);
    arb_clear(t); arb_clear(t2); arb_clear(t3); arb_clear(s13); arb_clear(s23);
}

static void
init_ext_acb(acb_ptr Y0, const acb_struct *y, const Fr *fr)
{
    acb_srcptr a = y + 0, b = y + 1, c = y + 2, pa = y + 3, pb = y + 4, pc = y + 5, z = y + 6, ph = y + 7;
    acb_t t, t2, t3, s13, s23, one, cc;
    int k;
    for (k = 0; k < 17; k++) acb_init(Y0 + k);
    acb_init(t); acb_init(t2); acb_init(t3); acb_init(s13); acb_init(s23);
    acb_init(one); acb_one(one); acb_init(cc);
    for (k = 0; k < 8; k++) acb_set(Y0 + k, y + k);
    /* I33 = mu12*a*a + mu3*(b*b + c*c) */
    acb_set_arb(cc, fr->mu12); acb_mul(t, a, cc, g_prec); acb_mul(t, t, a, g_prec);
    acb_mul(t2, b, b, g_prec); acb_mul(t3, c, c, g_prec);
    acb_add(t2, t2, t3, g_prec); acb_set_arb(cc, fr->mu3); acb_mul(t2, t2, cc, g_prec);
    acb_add(t, t, t2, g_prec);
    acb_div(Y0 + 10, one, t, g_prec);
    acb_div(Y0 + 8, one, a, g_prec);
    acb_div(Y0 + 9, one, c, g_prec);
    /* s13 */
    acb_set_arb(cc, fr->c13); acb_mul(t, a, cc, g_prec); acb_sub(t, t, b, g_prec);
    acb_mul(s13, t, t, g_prec); acb_mul(t2, c, c, g_prec); acb_add(s13, s13, t2, g_prec);
    acb_set_arb(cc, fr->c23); acb_mul(t, a, cc, g_prec); acb_add(t, t, b, g_prec);
    acb_mul(s23, t, t, g_prec); acb_add(s23, s23, t2, g_prec);
    acb_sqrt(t, s13, g_prec); acb_div(Y0 + 11, one, t, g_prec);
    acb_sqrt(t, s23, g_prec); acb_div(Y0 + 12, one, t, g_prec);
    /* r = sqrt(mu*mu - z*z) */
    acb_mul(t, z, z, g_prec); acb_set_arb(cc, fr->mu2);
    acb_sub(t, cc, t, g_prec);
    acb_sqrt(Y0 + 13, t, g_prec);
    acb_div(Y0 + 14, one, Y0 + 13, g_prec);
    acb_sin(Y0 + 15, ph, g_prec);
    acb_cos(Y0 + 16, ph, g_prec);
    acb_clear(t); acb_clear(t2); acb_clear(t3); acb_clear(s13); acb_clear(s23);
    acb_clear(one); acb_clear(cc);
}

/* --------------------------------------------------------- series_ext driver */
#define SER_POOL 600

static PyObject *
py_series_ext_arb(PyObject *self, PyObject *args)
{
    PyObject *y0list, *frlist, *out = NULL;
    long Nl;
    slong N, cap, it, i, k;
    Fr fr;
    arb_struct y0[8], Y0[17];
    arb_poly_struct *Ye, *F, *pool;
    int frd = 0, y0d = 0;
    slong init_y0 = 0, init_Y0 = 0, init_polys = 0;

    if (!PyArg_ParseTuple(args, "OOl", &y0list, &frlist, &Nl)) return NULL;
    N = (slong) Nl;
    if (N < 1) { PyErr_SetString(PyExc_ValueError, "N"); return NULL; }
    if (!PyList_Check(y0list) || PyList_GET_SIZE(y0list) != 8) {
        PyErr_SetString(PyExc_TypeError, "y0 must be 8 packed balls");
        return NULL;
    }
    fr_init(&fr); frd = 1;
    if (fr_from_py(&fr, frlist) != 0) goto done;
    for (i = 0; i < 8; i++) { arb_init(y0 + i); }
    y0d = 1;
    for (i = 0; i < 8; i++)
        if (arb_from_py(y0 + i, PyList_GET_ITEM(y0list, i)) != 0) goto done;
    init_ext_arb(Y0, y0, &fr);
    init_Y0 = 1;

    Ye = flint_malloc(17 * sizeof(arb_poly_struct));
    F  = flint_malloc(17 * sizeof(arb_poly_struct));
    pool = flint_malloc(SER_POOL * sizeof(arb_poly_struct));
    for (i = 0; i < 17; i++) { arb_poly_init(Ye + i); arb_poly_init(F + i); }
    for (i = 0; i < SER_POOL; i++) arb_poly_init(pool + i);
    init_polys = 1;
    for (i = 0; i < 17; i++) arb_poly_set_coeff_arb(Ye + i, 0, Y0 + i);

    for (it = 0; it < N; it++) {
        cap = (it + 2 < N) ? (it + 2) : N;
        arb_vf8ext(F, Ye, &fr, cap, pool);
        for (i = 0; i < 17; i++) {
            slong len = arb_poly_length(F + i);
            arb_poly_struct *d = Ye + i;
            arb_poly_zero(d);
            arb_poly_set_coeff_arb(d, 0, Y0 + i);
            for (k = 1; k < cap; k++) {
                arb_t c;
                if (k - 1 >= len) break;
                arb_init(c);
                arb_div_si(c, (F + i)->coeffs + (k - 1), k, g_prec);
                arb_poly_set_coeff_arb(d, k, c);
                arb_clear(c);
            }
        }
    }
    out = PyList_New(17);
    if (out == NULL) goto done;
    for (i = 0; i < 17; i++) {
        PyObject *row = PyList_New(N);
        if (row == NULL) goto done;
        for (k = 0; k < N; k++) {
            arb_t c;
            PyObject *o;
            arb_init(c);
            arb_poly_get_coeff_arb(c, Ye + i, k);
            o = ball_new_arb(c);
            arb_clear(c);
            if (o == NULL) { Py_DECREF(row); goto done; }
            PyList_SET_ITEM(row, k, o);
        }
        PyList_SET_ITEM(out, i, row);
    }
done:
    if (PyErr_Occurred()) { Py_XDECREF(out); out = NULL; }
    if (init_polys) {
        for (i = 0; i < 17; i++) { arb_poly_clear(Ye + i); arb_poly_clear(F + i); }
        for (i = 0; i < SER_POOL; i++) arb_poly_clear(pool + i);
        flint_free(Ye); flint_free(F); flint_free(pool);
    }
    if (init_Y0) for (i = 0; i < 17; i++) arb_clear(Y0 + i);
    if (y0d) for (i = 0; i < 8; i++) arb_clear(y0 + i);
    if (frd) fr_clear(&fr);
    return out;
}

static PyObject *
py_series_ext_acb(PyObject *self, PyObject *args)
{
    PyObject *y0list, *frlist, *out = NULL;
    long Nl;
    slong N, cap, it, i, k;
    Fr fr;
    acb_struct y0[8], Y0[17];
    acb_poly_struct *Ye, *F, *pool;
    int frd = 0, y0d = 0;
    slong init_Y0 = 0, init_polys = 0;

    if (!PyArg_ParseTuple(args, "OOl", &y0list, &frlist, &Nl)) return NULL;
    N = (slong) Nl;
    if (N < 1) { PyErr_SetString(PyExc_ValueError, "N"); return NULL; }
    if (!PyList_Check(y0list) || PyList_GET_SIZE(y0list) != 8) {
        PyErr_SetString(PyExc_TypeError, "y0 must be 8 packed acb");
        return NULL;
    }
    fr_init(&fr); frd = 1;
    if (fr_from_py(&fr, frlist) != 0) goto done;
    for (i = 0; i < 8; i++) { acb_init(y0 + i); }
    y0d = 1;
    for (i = 0; i < 8; i++)
        if (acb_from_py(y0 + i, PyList_GET_ITEM(y0list, i)) != 0) goto done;
    init_ext_acb(Y0, y0, &fr);
    init_Y0 = 1;

    Ye = flint_malloc(17 * sizeof(acb_poly_struct));
    F  = flint_malloc(17 * sizeof(acb_poly_struct));
    pool = flint_malloc(SER_POOL * sizeof(acb_poly_struct));
    for (i = 0; i < 17; i++) { acb_poly_init(Ye + i); acb_poly_init(F + i); }
    for (i = 0; i < SER_POOL; i++) acb_poly_init(pool + i);
    init_polys = 1;
    for (i = 0; i < 17; i++) {
        acb_poly_set_coeff_acb(Ye + i, 0, Y0 + i);
    }
    for (it = 0; it < N; it++) {
        cap = (it + 2 < N) ? (it + 2) : N;
        acb_vf8ext(F, Ye, &fr, cap, pool);
        for (i = 0; i < 17; i++) {
            slong len = acb_poly_length(F + i);
            acb_poly_struct *d = Ye + i;
            acb_poly_zero(d);
            acb_poly_set_coeff_acb(d, 0, Y0 + i);
            for (k = 1; k < cap; k++) {
                acb_t c;
                if (k - 1 >= len) break;
                acb_init(c);
                acb_div_si(c, (F + i)->coeffs + (k - 1), k, g_prec);
                acb_poly_set_coeff_acb(d, k, c);
                acb_clear(c);
            }
        }
    }
    out = PyList_New(17);
    if (out == NULL) goto done;
    for (i = 0; i < 17; i++) {
        PyObject *row = PyList_New(N);
        if (row == NULL) goto done;
        for (k = 0; k < N; k++) {
            acb_t c;
            PyObject *o;
            acb_init(c);
            acb_poly_get_coeff_acb(c, Ye + i, k);
            o = ball_new_acb(c);
            acb_clear(c);
            if (o == NULL) { Py_DECREF(row); goto done; }
            PyList_SET_ITEM(row, k, o);
        }
        PyList_SET_ITEM(out, i, row);
    }
done:
    if (PyErr_Occurred()) { Py_XDECREF(out); out = NULL; }
    if (init_polys) {
        for (i = 0; i < 17; i++) { acb_poly_clear(Ye + i); acb_poly_clear(F + i); }
        for (i = 0; i < SER_POOL; i++) acb_poly_clear(pool + i);
        flint_free(Ye); flint_free(F); flint_free(pool);
    }
    if (init_Y0) for (i = 0; i < 17; i++) acb_clear(Y0 + i);
    if (y0d) for (i = 0; i < 8; i++) acb_clear(y0 + i);
    if (frd) fr_clear(&fr);
    return out;
}

#include <stdlib.h>
#include <time.h>
static double f8d_now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
double g_t_mullow = 0, g_t_add = 0; long g_n_mullow = 0;
#include "jet8.inc"

/* ------------------------------------------------------------- fixed8 driver */
#define JPOOL 300

static void
j8_free_pool(void)
{
    int i;
    if (g_jpool) {
        for (i = 0; i < JPOOL * JN; i++) arb_poly_clear(g_jpool + i);
        flint_free(g_jpool);
        g_jpool = NULL;
    }
    if (g_jscr) {
        for (i = 0; i < 16; i++) arb_poly_clear(g_jscr + i);
        flint_free(g_jscr);
        g_jscr = NULL;
    }
}

static int
j8_alloc_pool(void)
{
    int i;
    g_jpool = flint_malloc((size_t) JPOOL * JN * sizeof(arb_poly_struct));
    for (i = 0; i < JPOOL * JN; i++) arb_poly_init(g_jpool + i);
    g_jscr = flint_malloc(16 * sizeof(arb_poly_struct));
    for (i = 0; i < 16; i++) arb_poly_init(g_jscr + i);
    return 0;
}

/*
 * fixed8(BY, fr_list, h_packed, N, deg, packed_flag)
 *   BY: 8 lists of N packed arb  (base time-Taylor series of the 8 chart comps)
 *   h:  packed arb step
 * returns [ [8 x ncol_d arb objects or packed tuples for d=1..deg] ]
 */
static PyObject *
py_fixed8(PyObject *self, PyObject *args)
{
    PyObject *BY, *frlist, *hobj;
    long Nl, degl, packed = 0;
    slong N, deg, i, k, d, j, mm;
    Fr fr;
    int frd = 0, ok = 0;
    arb_t h;
    arb_mat_struct *A = NULL, *Yk = NULL;
    arb_mat_struct *Gm = NULL, *w = NULL, *tmpm = NULL, *Dout[3];
    JP X[8];
    JP OUT[8];
    PyObject *res = NULL;
    int prev_jn;
    slong ncol;

    if (!PyArg_ParseTuple(args, "OOOll|l", &BY, &frlist, &hobj, &Nl, &degl, &packed))
        return NULL;
    N = (slong) Nl; deg = (slong) degl;
    if (N < 2 || deg < 1 || deg > 3) {
        PyErr_SetString(PyExc_ValueError, "N/deg out of range");
        return NULL;
    }
    j_init();
    fr_init(&fr); frd = 1;
    if (fr_from_py(&fr, frlist) != 0) goto done;
    arb_init(h);
    if (arb_from_py(h, hobj) != 0) goto done;
    if (!PyList_Check(BY) || PyList_GET_SIZE(BY) != 8) {
        PyErr_SetString(PyExc_TypeError, "BY must be 8 lists");
        goto done;
    }
    j8_alloc_pool();
    ok = 1;
    g_jn = 0;
    for (i = 0; i < 8; i++) X[i] = g_jpool + (g_jn++) * JN;
    for (i = 0; i < 8; i++) {
        PyObject *ys = PyList_GET_ITEM(BY, i);
        if (!PyList_Check(ys) || PyList_GET_SIZE(ys) < N) {
            PyErr_SetString(PyExc_TypeError, "BY[i] must have N packed entries");
            goto done;
        }
        for (k = 0; k < N; k++) {
            arb_t v;
            arb_init(v);
            if (arb_from_py(v, PyList_GET_ITEM(ys, k)) != 0) { arb_clear(v); goto done; }
            arb_poly_set_coeff_arb(X[i] + 0, k, v);
            arb_clear(v);
        }
    }

    A = flint_malloc((N - 1) * sizeof(arb_mat_struct));   /* 8 x 8 coefficient mats (d=1) */
    for (k = 0; k < N - 1; k++) arb_mat_init(A + k, 8, 8);
    Yk = flint_malloc(N * sizeof(arb_mat_struct));
    w = flint_malloc(sizeof(arb_mat_struct)); arb_mat_init(w, 8, 8);   /* resized per degree below */
    tmpm = flint_malloc(sizeof(arb_mat_struct)); arb_mat_init(tmpm, 8, 8);
    for (d = 0; d < 3; d++) Dout[d] = NULL;

    for (d = 1; d <= deg; d++) {
        ncol = j_nmon[d];
        arb_mat_clear(w); arb_mat_init(w, 8, ncol);
        arb_mat_clear(tmpm); arb_mat_init(tmpm, 8, ncol);
        /* zero pool slots used by the previous degree evaluation */
        if (d > 1) {
            int jx;
            for (jx = 8; jx < prev_jn; jx++)
                for (mm = 0; mm < JN; mm++) arb_poly_zero(g_jpool + jx * JN + mm);
        }
        g_jn = 8;
        /* append the degree-d identity / zero layer to X */
        if (d == 1) {
            for (i = 0; i < 8; i++) {
                for (j = 0; j < 8; j++) {
                    arb_poly_zero(X[i] + j_off[1] + j);
                    if (j == i) {
                        arb_t one; arb_init(one); arb_one(one);
                        arb_poly_set_coeff_arb(X[i] + j_off[1] + j, 0, one);
                        arb_clear(one);
                    }
                }
            }
        }
        /* field: OUT[0..7] at degree d */
        { double _t0 = f8d_now(); g_t_mullow = 0; g_t_add = 0; g_n_mullow = 0;
          j8_vecfield(OUT, X, &fr, (int) d, N);
          if (getenv("FAST8D_TIMING")) fprintf(stderr, "[f8d] field d=%ld: %.3fs jn=%d mullow %ld calls %.3fs add %.3fs\n", (long)d, f8d_now() - _t0, g_jn, g_n_mullow, g_t_mullow, g_t_add); }
        prev_jn = g_jn;

        /* coefficient matrices Gm[k] = 8 x ncol from OUT[i] layer d, coeff k */
        Gm = flint_malloc((N - 1) * sizeof(arb_mat_struct));
        for (k = 0; k < N - 1; k++) arb_mat_init(Gm + k, 8, ncol);
        for (k = 0; k < N - 1; k++)
            for (i = 0; i < 8; i++)
                for (mm = 0; mm < ncol; mm++) {
                    arb_t v; arb_init(v);
                    arb_poly_get_coeff_arb(v, OUT[i] + j_off[d] + mm, k);
                    arb_set(arb_mat_entry(Gm + k, i, mm), v);
                    arb_clear(v);
                }
        if (d == 1) {
            for (k = 0; k < N - 1; k++) arb_mat_set(A + k, Gm + k);
        }
        /* Y recurrence */
        if (d > 1) for (k = 0; k < N; k++) arb_mat_clear(Yk + k);
        for (k = 0; k < N; k++) arb_mat_init(Yk + k, 8, ncol);
        if (d == 1) arb_mat_one(Yk + 0);
        for (k = 0; k < N - 1; k++) {
            arb_mat_set(w, Gm + k);
            for (j = 0; j < k; j++) {
                arb_mat_mul(tmpm, A + j, Yk + (k - j), g_prec);
                arb_mat_add(w, w, tmpm, g_prec);
            }
            arb_mat_scalar_div_si(Yk + (k + 1), w, (slong) (k + 1), g_prec);
        }
        if (d < deg) {
            for (i = 0; i < 8; i++)
                for (mm = 0; mm < ncol; mm++) {
                    arb_poly_struct *p = X[i] + j_off[d] + mm;
                    arb_poly_zero(p);
                    for (k = 0; k < N; k++)
                        arb_poly_set_coeff_arb(p, k, arb_mat_entry(Yk + k, i, mm));
                }
        }
        /* Horner evaluation at t = h */
        {
            arb_mat_struct *Hw = flint_malloc(sizeof(arb_mat_struct));
            arb_mat_struct *Ht = flint_malloc(sizeof(arb_mat_struct));
            arb_mat_init(Hw, 8, ncol);
            arb_mat_init(Ht, 8, ncol);
            arb_mat_set(Hw, Yk + (N - 1));
            for (k = N - 2; k >= 0; k--) {
                arb_mat_scalar_mul_arb(Ht, Hw, h, g_prec);
                arb_mat_add(Hw, Ht, Yk + k, g_prec);
            }
            Dout[d - 1] = flint_malloc(sizeof(arb_mat_struct));
            arb_mat_init(Dout[d - 1], 8, ncol);
            arb_mat_set(Dout[d - 1], Hw);
            arb_mat_clear(Hw); arb_mat_clear(Ht);
            flint_free(Hw); flint_free(Ht);
        }
        for (k = 0; k < N - 1; k++) arb_mat_clear(Gm + k);
        flint_free(Gm); Gm = NULL;
    }

    res = PyList_New(deg);
    if (res == NULL) goto done;
    for (d = 1; d <= deg; d++) {
        ncol = j_nmon[d];
        PyObject *layer = PyList_New(8 * ncol);
        if (layer == NULL) goto done;
        {
            slong t2 = 0;
            for (i = 0; i < 8; i++)
                for (mm = 0; mm < ncol; mm++) {
                    PyObject *v = packed ? arb_to_py(arb_mat_entry(Dout[d - 1], i, mm))
                                         : ball_new_arb(arb_mat_entry(Dout[d - 1], i, mm));
                    if (v == NULL) { Py_DECREF(layer); goto done; }
                    PyList_SET_ITEM(layer, t2++, v);
                }
        }
        PyList_SET_ITEM(res, d - 1, layer);
    }

done:
    if (PyErr_Occurred()) { Py_XDECREF(res); res = NULL; }
    for (d = 0; d < 3; d++) if (Dout[d]) { arb_mat_clear(Dout[d]); flint_free(Dout[d]); }
    if (Gm) { for (k = 0; k < N - 1; k++) arb_mat_clear(Gm + k); flint_free(Gm); }
    if (Yk) { for (k = 0; k < N; k++) arb_mat_clear(Yk + k); flint_free(Yk); }
    if (A) { for (k = 0; k < N - 1; k++) arb_mat_clear(A + k); flint_free(A); }
    if (w) { arb_mat_clear(w); flint_free(w); }
    if (tmpm) { arb_mat_clear(tmpm); flint_free(tmpm); }
    arb_clear(h);
    if (ok) j8_free_pool();
    if (frd) fr_clear(&fr);
    return res;
}

/* debug: evaluate the jet field once on X = (BY, identity layer 1) at degree 1 */
static PyObject *
py_jet_dbg(PyObject *self, PyObject *args)
{
    PyObject *BY, *frlist;
    long Nl;
    slong N, i, k, mm;
    Fr fr; int frd = 0, ok = 0;
    JP X[8], OUT[8];
    PyObject *res = NULL;
    if (!PyArg_ParseTuple(args, "OOl", &BY, &frlist, &Nl)) return NULL;
    N = (slong) Nl;
    j_init();
    fr_init(&fr); frd = 1;
    if (fr_from_py(&fr, frlist) != 0) goto done;
    j8_alloc_pool(); ok = 1; g_jn = 0;
    for (i = 0; i < 8; i++) X[i] = g_jpool + (g_jn++) * JN;
    for (i = 0; i < 8; i++) {
        PyObject *ys = PyList_GET_ITEM(BY, i);
        for (k = 0; k < N; k++) {
            arb_t v; arb_init(v);
            if (arb_from_py(v, PyList_GET_ITEM(ys, k)) != 0) { arb_clear(v); goto done; }
            arb_poly_set_coeff_arb(X[i] + 0, k, v);
            arb_clear(v);
        }
        for (k = 0; k < 8; k++) {
            arb_poly_zero(X[i] + j_off[1] + k);
            if (k == i) { arb_t one; arb_init(one); arb_one(one);
                arb_poly_set_coeff_arb(X[i] + j_off[1] + k, 0, one); arb_clear(one); }
        }
    }
    j8_vecfield(OUT, X, &fr, 1, N);
    res = PyList_New(8);
    for (i = 0; i < 8; i++) {
        PyObject *layer = PyList_New(8 * N);
        slong t = 0;
        for (k = 0; k < 8; k++)
            for (mm = 0; mm < N; mm++) {
                arb_t v; arb_init(v);
                arb_poly_get_coeff_arb(v, OUT[i] + j_off[1] + k, mm);
                PyList_SET_ITEM(layer, t++, arb_to_py(v));
                arb_clear(v);
            }
        PyList_SET_ITEM(res, i, layer);
    }
done:
    if (PyErr_Occurred()) { Py_XDECREF(res); res = NULL; }
    if (ok) j8_free_pool();
    if (frd) fr_clear(&fr);
    return res;
}

/* debug: apply one jet operation to X = (BY, identity layer 1) at deg 1 */
static PyObject *
py_jet_op(PyObject *self, PyObject *args)
{
    PyObject *BY, *frlist;
    long Nl, opl;
    slong N, i, k, mm, deg = 1;
    Fr fr; int frd = 0, ok = 0;
    JP X[8], R, Rt;
    PyObject *res = NULL;
    if (!PyArg_ParseTuple(args, "OOl" "l", &BY, &frlist, &Nl, &opl)) return NULL;
    N = (slong) Nl;
    j_init();
    fr_init(&fr); frd = 1;
    if (fr_from_py(&fr, frlist) != 0) goto done;
    j8_alloc_pool(); ok = 1; g_jn = 0;
    for (i = 0; i < 8; i++) X[i] = g_jpool + (g_jn++) * JN;
    for (i = 0; i < 8; i++) {
        PyObject *ys = PyList_GET_ITEM(BY, i);
        for (k = 0; k < N; k++) {
            arb_t v; arb_init(v);
            if (arb_from_py(v, PyList_GET_ITEM(ys, k)) != 0) { arb_clear(v); goto done; }
            arb_poly_set_coeff_arb(X[i] + 0, k, v);
            arb_clear(v);
        }
        for (k = 0; k < 8; k++) {
            arb_poly_zero(X[i] + j_off[1] + k);
            if (k == i) { arb_t one; arb_init(one); arb_one(one);
                arb_poly_set_coeff_arb(X[i] + j_off[1] + k, 0, one); arb_clear(one); }
        }
    }
    R = g_jpool + (g_jn++) * JN;
    Rt = R;
    if (opl == 1) j8_sincos(R, X[7], (int) deg, N, 0);
    else if (opl == 2) j8_sincos(R, X[7], (int) deg, N, 1);
    else if (opl == 3) j8_power(R, X[0], 0, (int) deg, N);
    else if (opl == 4) j8_power(R, X[0], 3, (int) deg, N);
    else if (opl == 5) j8_power(R, X[0], 1, (int) deg, N);
    else if (opl == 6) j8_mul(R, X[0], X[1], (int) deg, N);
    else if (opl == 7) j8_mul(R, X[0], X[0], (int) deg, N);
    else if (opl == 8) j8_power(R, X[6], 2, (int) deg, N);
    else if (opl >= 10) {
        JP t = g_jpool + (g_jn++) * JN, t2 = g_jpool + (g_jn++) * JN, t3 = g_jpool + (g_jn++) * JN;
        JP a2 = g_jpool + (g_jn++) * JN, b2 = g_jpool + (g_jn++) * JN, c2 = g_jpool + (g_jn++) * JN;
        JP I33 = g_jpool + (g_jn++) * JN, iI = g_jpool + (g_jn++) * JN;
        JP r = g_jpool + (g_jn++) * JN, cc = g_jpool + (g_jn++) * JN, ss = g_jpool + (g_jn++) * JN;
        JP M0 = g_jpool + (g_jn++) * JN, M2 = g_jpool + (g_jn++) * JN;
        JP u3 = g_jpool + (g_jn++) * JN, z = X[6], ph = X[7];
        JP c = X[2];
        j8_mul(a2, X[0], X[0], (int) deg, N);
        j8_mul(b2, X[1], X[1], (int) deg, N);
        j8_mul(c2, c, c, (int) deg, N);
        if (opl == 10 || opl >= 11) {
            j8_smul(t, a2, fr.mu12, (int) deg);
            j8_add(t2, b2, c2, (int) deg, N);
            j8_smul(t2, t2, fr.mu3, (int) deg);
            j8_add(I33, t, t2, (int) deg, N);
            if (opl == 10) Rt = I33;
        }
        if (opl >= 11) { j8_power(iI, I33, 0, (int) deg, N); if (opl == 11) Rt = iI; }
        if (opl >= 12) {
            j8_mul(t, z, z, (int) deg, N);
            j8_neg_add_scalar(t2, t, fr.mu2, (int) deg);
            if (opl == 17) Rt = t2;
            j8_power(r, t2, 3, (int) deg, N);
            if (opl == 12) Rt = r;
        }
        if (opl == 17) goto dbg_out;
        if (opl >= 13) {
            j8_sincos(cc, ph, (int) deg, N, 1);
            j8_sincos(ss, ph, (int) deg, N, 0);
            if (opl == 13) Rt = cc;
            if (opl == 14) Rt = ss;
        }
        if (opl >= 15) {
            j8_smul(t, cc, fr.f1[2], (int) deg); j8_smul(t2, ss, fr.f2[2], (int) deg);
            j8_add(t3, t, t2, (int) deg, N); j8_mul(t, r, t3, (int) deg, N);
            j8_smul(t2, z, fr.f3[2], (int) deg); j8_add(M2, t, t2, (int) deg, N);
            if (opl == 15) Rt = M2;
            j8_mul(u3, M2, iI, (int) deg, N);
            if (opl == 16) Rt = u3;
        }
    }
dbg_out:
    res = PyList_New(8 * N);
    { slong t = 0;
      for (k = 0; k < 8; k++)
        for (mm = 0; mm < N; mm++) {
            arb_t v; arb_init(v);
            arb_poly_get_coeff_arb(v, Rt + j_off[1] + k, mm);
            PyList_SET_ITEM(res, t++, arb_to_py(v));
            arb_clear(v);
        }
    }
done:
    if (PyErr_Occurred()) { Py_XDECREF(res); res = NULL; }
    if (ok) j8_free_pool();
    if (frd) fr_clear(&fr);
    return res;
}

static PyObject *
py_set_prec(PyObject *self, PyObject *args)
{
    long p;
    if (!PyArg_ParseTuple(args, "l", &p)) return NULL;
    g_prec = (slong) p;
    Py_RETURN_NONE;
}

static PyMethodDef methods[] = {
    {"series_ext_arb", py_series_ext_arb, METH_VARARGS, "17D Picard time-Taylor series (arb)"},
    {"series_ext_acb", py_series_ext_acb, METH_VARARGS, "17D Picard time-Taylor series (acb)"},
    {"fixed8", py_fixed8, METH_VARARGS, "spatial jet of the time-h flow (deg<=3)"},
    {"jet_dbg", py_jet_dbg, METH_VARARGS, "debug: jet field at degree 1 on identity layer"},
    {"jet_op", py_jet_op, METH_VARARGS, "debug: one jet operation at degree 1"},
    {"set_prec", py_set_prec, METH_VARARGS, "set working precision"},
    {NULL, NULL, 0, NULL}
};

static struct PyModuleDef moduledef = {
    PyModuleDef_HEAD_INIT, "_fast8d", "FLINT C acceleration for the 3D 8D chart engine",
    -1, methods, NULL, NULL, NULL, NULL
};

PyMODINIT_FUNC
PyInit__fast8d(void)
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
    }
    exc = PyErr_NewException("_fast8d.Rejected", PyExc_ArithmeticError, NULL);
    if (exc == NULL) { Py_DECREF(m); return NULL; }
    Py_INCREF(exc);
    g_rejected = exc;
    PyModule_AddObject(m, "Rejected", exc);
    return m;
}
