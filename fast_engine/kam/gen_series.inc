/*
 * gen_series.inc -- coefficient recurrence of kam.series.Series, generic in the
 * level-1 algebra.  Included once per scalar type from _fast.c.
 *
 * Required macros before inclusion:
 *   S_T          scalar type (arb_t / acb_t)
 *   S_SRC, S_PTR pointer types
 *   S_SET S_ZERO S_ADD S_SUB S_MUL S_DIV S_DIV_SI S_MUL_SI S_NEG S_SQRT S_INV
 *   S_SET_D      set from a double (exact for dyadic doubles)
 *   S_VEC_INIT S_VEC_CLEAR
 *   S_FN(name)   name mangling
 *
 * Every expression is the same sequence of operations as the Python code it
 * replaces (kam/series.py), so the results agree bit for bit.
 */

/* one process-wide scratch pool per scalar type; functions take disjoint
   slices so that nested calls cannot clobber each other */
static S_PTR
S_FN(scratch)(void)
{
    static S_PTR buf = NULL;
    if (buf == NULL) buf = S_VEC_INIT(24);
    return buf;
}

typedef struct
{
    slong N;
    S_PTR Y[6];
    S_PTR iq1, iq12, iq13, S, S2, r2, r3i, u2, u3i, d, Sq12,
          P3Q3, SQ3, P3Q2, SQ2, P3SQ, P3P2;
} S_FN(Serc);

static void
S_FN(ser_alloc)(S_FN(Serc) * s, slong N)
{
    int i;
    s->N = N;
    for (i = 0; i < 6; i++) s->Y[i] = S_VEC_INIT(N);
    s->iq1 = S_VEC_INIT(N);  s->iq12 = S_VEC_INIT(N); s->iq13 = S_VEC_INIT(N);
    s->S = S_VEC_INIT(N);    s->S2 = S_VEC_INIT(N);   s->r2 = S_VEC_INIT(N);
    s->r3i = S_VEC_INIT(N);  s->u2 = S_VEC_INIT(N);   s->u3i = S_VEC_INIT(N);
    s->d = S_VEC_INIT(N);    s->Sq12 = S_VEC_INIT(N);
    s->P3Q3 = S_VEC_INIT(N); s->SQ3 = S_VEC_INIT(N);  s->P3Q2 = S_VEC_INIT(N);
    s->SQ2 = S_VEC_INIT(N);  s->P3SQ = S_VEC_INIT(N); s->P3P2 = S_VEC_INIT(N);
}

static void
S_FN(ser_clear)(S_FN(Serc) * s)
{
    int i;
    for (i = 0; i < 6; i++) S_VEC_CLEAR(s->Y[i], s->N);
    S_VEC_CLEAR(s->iq1, s->N);  S_VEC_CLEAR(s->iq12, s->N);
    S_VEC_CLEAR(s->iq13, s->N); S_VEC_CLEAR(s->S, s->N);
    S_VEC_CLEAR(s->S2, s->N);   S_VEC_CLEAR(s->r2, s->N);
    S_VEC_CLEAR(s->r3i, s->N);  S_VEC_CLEAR(s->u2, s->N);
    S_VEC_CLEAR(s->u3i, s->N);  S_VEC_CLEAR(s->d, s->N);
    S_VEC_CLEAR(s->Sq12, s->N);
    S_VEC_CLEAR(s->P3Q3, s->N); S_VEC_CLEAR(s->SQ3, s->N);
    S_VEC_CLEAR(s->P3Q2, s->N); S_VEC_CLEAR(s->SQ2, s->N);
    S_VEC_CLEAR(s->P3SQ, s->N); S_VEC_CLEAR(s->P3P2, s->N);
}

/* coefficient n of a*b */
static void
S_FN(ser_muln)(S_T res, S_SRC a, S_SRC b, slong n)
{
    slong k;
    S_PTR sc = S_FN(scratch)() + 0;
    S_MUL(sc + 0, a + 0, b + n, g_prec);
    for (k = 1; k <= n; k++) {
        S_MUL(sc + 1, a + k, b + (n - k), g_prec);
        S_ADD(sc + 0, sc + 0, sc + 1, g_prec);
    }
    S_SET(res, sc + 0);
}

/* coefficient n of a*a
 *
 * The operands are copied first: FLINT's acb_mul shortcuts x == y to acb_sqr,
 * which is tighter than the product python-flint forms from two distinct
 * temporaries, and the recurrence must reproduce the latter exactly. */
static void
S_FN(ser_sqrn)(S_T res, S_SRC a, slong n)
{
    slong k;
    S_PTR sc = S_FN(scratch)() + 2;      /* slots 2, 3, 4 */
    if (n == 0) {
        S_SET(sc + 2, a);
        S_MUL(res, sc + 2, a, g_prec);
        return;
    }
    S_MUL(sc + 0, a + 0, a + n, g_prec);
    S_ADD(sc + 0, sc + 0, sc + 0, g_prec);
    if (n % 2 == 0) {
        S_SET(sc + 2, a + (n / 2));
        S_MUL(sc + 1, sc + 2, a + (n / 2), g_prec);
        S_ADD(sc + 0, sc + 0, sc + 1, g_prec);
    }
    for (k = 1; k < (n + 1) / 2; k++) {
        S_MUL(sc + 1, a + k, a + (n - k), g_prec);
        S_MUL_SI(sc + 1, sc + 1, 2, g_prec);
        S_ADD(sc + 0, sc + 0, sc + 1, g_prec);
    }
    S_SET(res, sc + 0);
}

/* w[n] = u^(-3/2)[n], from (w' u) = -3/2 (w u') */
static void
S_FN(ser_inv3h_extend)(S_PTR u, S_PTR w, slong n)
{
    slong k;
    S_PTR sc = S_FN(scratch)() + 6;
    S_PTR t1 = sc + 0, t2 = sc + 1, num = sc + 2, t = sc + 3, c = sc + 4;

    if (n == 0) {
        /* L1.inv3h(u0) = 1 / (u0 * sqrt(u0)) */
        S_SQRT(t, u + 0, g_prec);
        S_MUL(t, u + 0, t, g_prec);
        S_INV(w + 0, t, g_prec);
        return;
    }
    S_MUL_SI(t, u + n, n, g_prec);
    S_MUL(t1, w + 0, t, g_prec);
    for (k = 1; k < n; k++) {
        S_MUL_SI(t, u + (n - k), n - k, g_prec);
        S_MUL(t, w + k, t, g_prec);
        S_ADD(t1, t1, t, g_prec);
    }
    S_SET_D(c, -1.5);
    if (n >= 2) {
        S_MUL(t2, w + 1, u + (n - 1), g_prec);
        for (k = 1; k < n - 1; k++) {
            S_MUL_SI(t, w + (k + 1), k + 1, g_prec);
            S_MUL(t, t, u + (n - 1 - k), g_prec);
            S_ADD(t2, t2, t, g_prec);
        }
        S_MUL(num, t1, c, g_prec);
        S_SUB(num, num, t2, g_prec);
    } else {
        S_MUL(num, t1, c, g_prec);
    }
    S_MUL_SI(t, u + 0, n, g_prec);
    S_DIV(w + n, num, t, g_prec);
}

/* append index n of every intermediate series */
static void
S_FN(ser_extend)(S_FN(Serc) * self, slong n)
{
    S_PTR sc = S_FN(scratch)() + 11;
    S_PTR t = sc + 0, t2 = sc + 1;
    S_SRC q1 = self->Y[0], q2 = self->Y[1], q3 = self->Y[2],
          p1 = self->Y[3], p2 = self->Y[4], p3 = self->Y[5];
    slong k;

    S_SUB(self->d + n, q1 + n, q2 + n, g_prec);
    S_FN(ser_sqrn)(self->r2 + n, q2, n);
    S_FN(ser_sqrn)(t, q3, n);
    S_ADD(self->r2 + n, self->r2 + n, t, g_prec);
    S_FN(ser_sqrn)(self->u2 + n, self->d, n);
    S_FN(ser_sqrn)(t, q3, n);
    S_ADD(self->u2 + n, self->u2 + n, t, g_prec);

    if (n == 0) {
        S_INV(self->iq1 + 0, q1 + 0, g_prec);        /* L1.inv */
    } else {
        S_MUL(t, self->iq1 + 0, q1 + n, g_prec);
        for (k = 1; k < n; k++) {
            S_MUL(t2, self->iq1 + k, q1 + (n - k), g_prec);
            S_ADD(t, t, t2, g_prec);
        }
        S_NEG(t, t);
        S_DIV(self->iq1 + n, t, q1 + 0, g_prec);
    }
    S_FN(ser_sqrn)(self->iq12 + n, self->iq1, n);
    if (n == 0) {
        S_MUL(self->iq13 + 0, self->iq12 + 0, self->iq1 + 0, g_prec);
    } else {
        S_FN(ser_muln)(self->iq13 + n, self->iq12, self->iq1, n);
    }
    S_FN(ser_muln)(t, q2, p3, n);
    S_FN(ser_muln)(t2, q3, p2, n);
    S_SUB(self->S + n, t, t2, g_prec);
    S_FN(ser_sqrn)(self->S2 + n, self->S, n);
    S_FN(ser_muln)(self->Sq12 + n, self->S, self->iq12, n);
    S_FN(ser_muln)(self->P3Q3 + n, p3, q3, n);
    S_FN(ser_muln)(self->SQ3 + n, self->S, q3, n);
    S_FN(ser_muln)(self->P3Q2 + n, p3, q2, n);
    S_FN(ser_muln)(self->SQ2 + n, self->S, q2, n);
    S_FN(ser_sqrn)(self->P3SQ + n, p3, n);
    S_FN(ser_muln)(self->P3P2 + n, p3, p2, n);
    S_FN(ser_inv3h_extend)(self->r2, self->r3i, n);
    S_FN(ser_inv3h_extend)(self->u2, self->u3i, n);
}

/* vector field coefficient n (kam/algebra.rhs_l1 as used by Series) */
static void
S_FN(ser_rhs)(S_FN(Serc) * self, slong n, S_PTR f)
{
    S_PTR sc = S_FN(scratch)() + 13;
    S_PTR t = sc + 0, t2 = sc + 1;
    S_SRC q1 = self->Y[0], q2 = self->Y[1], q3 = self->Y[2],
          p1 = self->Y[3], p2 = self->Y[4], p3 = self->Y[5];

    /* f0 = 2 p1 + p2 */
    S_MUL_SI(t, p1 + n, 2, g_prec);
    S_ADD(f + 0, t, p2 + n, g_prec);
    /* f1 = 2 p2 + p1 + p3 q3/q1 - 2 Sigma q3/q1^2 */
    S_MUL_SI(t, p2 + n, 2, g_prec);
    S_ADD(t, t, p1 + n, g_prec);
    S_FN(ser_muln)(t2, self->P3Q3, self->iq1, n);
    S_ADD(t, t, t2, g_prec);
    S_FN(ser_muln)(t2, self->SQ3, self->iq12, n);
    S_MUL_SI(t2, t2, 2, g_prec);
    S_SUB(f + 1, t, t2, g_prec);
    /* f2 = 2 p3 - Sigma/q1 - p3 q2/q1 + 2 Sigma q2/q1^2 */
    S_MUL_SI(t, p3 + n, 2, g_prec);
    S_FN(ser_muln)(t2, self->S, self->iq1, n);
    S_SUB(t, t, t2, g_prec);
    S_FN(ser_muln)(t2, self->P3Q2, self->iq1, n);
    S_SUB(t, t, t2, g_prec);
    S_FN(ser_muln)(t2, self->SQ2, self->iq12, n);
    S_MUL_SI(t2, t2, 2, g_prec);
    S_ADD(f + 2, t, t2, g_prec);
    /* f3 = -Sigma p3/q1^2 + 2 Sigma^2/q1^3 - 1/q1^2 - d/u^3 */
    S_FN(ser_muln)(t, self->Sq12, p3, n);
    S_NEG(t, t);
    S_FN(ser_muln)(t2, self->S2, self->iq13, n);
    S_MUL_SI(t2, t2, 2, g_prec);
    S_ADD(t, t, t2, g_prec);
    S_SUB(t, t, self->iq12 + n, g_prec);
    S_FN(ser_muln)(t2, self->d, self->u3i, n);
    S_SUB(f + 3, t, t2, g_prec);
    /* f4 = p3^2/q1 - 2 Sigma p3/q1^2 - q2/r^3 + d/u^3 */
    S_FN(ser_muln)(t, self->P3SQ, self->iq1, n);
    S_FN(ser_muln)(t2, self->Sq12, p3, n);
    S_MUL_SI(t2, t2, 2, g_prec);
    S_SUB(t, t, t2, g_prec);
    S_FN(ser_muln)(t2, q2, self->r3i, n);
    S_SUB(t, t, t2, g_prec);
    S_FN(ser_muln)(t2, self->d, self->u3i, n);
    S_ADD(f + 4, t, t2, g_prec);
    /* f5 = -p3 p2/q1 + 2 Sigma p2/q1^2 - q3/r^3 - q3/u^3 */
    S_FN(ser_muln)(t, self->P3P2, self->iq1, n);
    S_NEG(t, t);
    S_FN(ser_muln)(t2, self->Sq12, p2, n);
    S_MUL_SI(t2, t2, 2, g_prec);
    S_ADD(t, t, t2, g_prec);
    S_FN(ser_muln)(t2, q3, self->r3i, n);
    S_SUB(t, t, t2, g_prec);
    S_FN(ser_muln)(t2, q3, self->u3i, n);
    S_SUB(f + 5, t, t2, g_prec);
}

/* full build: y0 is an array of six level-1 elements */
static void
S_FN(ser_build)(S_FN(Serc) * self, S_SRC y0)
{
    slong n;
    int i;
    S_PTR f = S_FN(scratch)() + 16;
    for (i = 0; i < 6; i++) S_SET(self->Y[i] + 0, y0 + i);
    for (n = 0; n < self->N - 1; n++) {
        S_FN(ser_extend)(self, n);
        S_FN(ser_rhs)(self, n, f);
        for (i = 0; i < 6; i++) {
            S_DIV_SI(self->Y[i] + (n + 1), f + i, n + 1, g_prec);
        }
    }
}
