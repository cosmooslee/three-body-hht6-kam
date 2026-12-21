/*
 * jet8.inc -- 8-variable spatial jet (degrees 0..3, 165 monomials) with
 * arb_series (arb_poly) time coefficients, and the spatial 3-jet field
 * vecfield8_direct of local8d.py, in C.
 *
 * Mirrors local8d.Multi (add/sub/neg/scalar/power/sin/cos) and
 * local8d.vecfield8_direct statement by statement.
 */
extern double g_t_mullow, g_t_add; extern long g_n_mullow;
#define JN 165

static int j_off[4] = {0, 1, 9, 45};
static int j_nmon[4] = {1, 8, 36, 120};
static int j_mon[JN][3];       /* variable indices, sorted */
static int j_mlen[JN];
static int j_ready = 0;

typedef struct
{
    int nout;
    int start[165];
    int cnt[165];
    int *pa;
    int *pb;
    int npair;
} JTab;

static JTab j_tab[4][4];
static int j_mult[JN][JN];     /* merged monomial index or -1 */

static int
j_key(int len, const int *m)
{
    int k, r = len;
    for (k = 0; k < len; k++) r = r * 8 + m[k];
    return r;
}

static void
j_init(void)
{
    int a, b, c, i, j, k, idx;
    int kmap[8 * 8 * 8 * 4 + 8];
    if (j_ready) return;
    for (i = 0; i < (int) (sizeof(kmap) / sizeof(int)); i++) kmap[i] = -1;
    idx = 0;
    /* deg 0 */
    j_mlen[idx] = 0; j_mon[idx][0] = 0; j_mon[idx][1] = 0; j_mon[idx][2] = 0;
    kmap[j_key(0, j_mon[idx])] = idx; idx++;
    /* deg 1 */
    for (a = 0; a < 8; a++) {
        j_mlen[idx] = 1; j_mon[idx][0] = a; j_mon[idx][1] = 0; j_mon[idx][2] = 0;
        kmap[j_key(1, j_mon[idx])] = idx; idx++;
    }
    /* deg 2 */
    for (a = 0; a < 8; a++) for (b = a; b < 8; b++) {
        j_mlen[idx] = 2; j_mon[idx][0] = a; j_mon[idx][1] = b; j_mon[idx][2] = 0;
        kmap[j_key(2, j_mon[idx])] = idx; idx++;
    }
    /* deg 3 */
    for (a = 0; a < 8; a++) for (b = a; b < 8; b++) for (c = b; c < 8; c++) {
        j_mlen[idx] = 3; j_mon[idx][0] = a; j_mon[idx][1] = b; j_mon[idx][2] = c;
        kmap[j_key(3, j_mon[idx])] = idx; idx++;
    }
    /* product table */
    for (i = 0; i < JN; i++) for (j = 0; j < JN; j++) {
        int m[3], li = j_mlen[i], lj = j_mlen[j], p = 0, q = 0, t = 0;
        if (li + lj > 3) { j_mult[i][j] = -1; continue; }
        while (p < li && q < lj) {
            if (j_mon[i][p] <= j_mon[j][q]) m[t++] = j_mon[i][p++];
            else m[t++] = j_mon[j][q++];
        }
        while (p < li) m[t++] = j_mon[i][p++];
        while (q < lj) m[t++] = j_mon[j][q++];
        while (t < 3) m[t++] = 0;
        j_mult[i][j] = kmap[j_key(li + lj, m)];
    }
    /* pair tables TAY[(a,b)]: for each output monomial of layer k=a+b, pairs
       (i in layer a order, j in layer b order) with merged monomial = out */
    for (a = 0; a <= 3; a++) for (b = 0; a + b <= 3; b++) {
        int kk = a + b;
        JTab *T = &j_tab[a][b];
        int cap = 0, cnt2;
        for (i = 0; i < j_nmon[a]; i++) for (j = 0; j < j_nmon[b]; j++) cap++;
        T->pa = flint_malloc(sizeof(int) * (cap + 1));
        T->pb = flint_malloc(sizeof(int) * (cap + 1));
        for (i = 0; i < JN; i++) { T->start[i] = 0; T->cnt[i] = 0; }
        cnt2 = 0;
        for (k = 0; k < j_nmon[kk]; k++) {
            int o = j_off[kk] + k;
            T->start[k] = cnt2;
            for (i = 0; i < j_nmon[a]; i++) for (j = 0; j < j_nmon[b]; j++) {
                if (j_mult[j_off[a] + i][j_off[b] + j] == o) {
                    T->pa[cnt2] = i; T->pb[cnt2] = j; cnt2++;
                }
            }
            T->cnt[k] = cnt2 - T->start[k];
        }
        T->npair = cnt2;
    }
    j_ready = 1;
}

/* ---- jet pool (set per fixed8 call) ---- */
typedef arb_poly_struct *JP;
static JP g_jpool = NULL;
static int g_jn = 0;
static arb_poly_struct *g_jscr = NULL;   /* 12 scratch polys */

#define JNEW(v) (v) = g_jpool + (g_jn++) * JN

/* layer extent up to degree deg */
static slong
j_extent(int deg) { return j_off[deg] + j_nmon[deg]; }

static void
j8_add(JP R, JP A, JP B, int deg, slong N)
{
    slong i, n = j_extent(deg);
    for (i = 0; i < n; i++) arb_poly_add_series(R + i, A + i, B + i, N, g_prec);
}

static void
j8_sub(JP R, JP A, JP B, int deg, slong N)
{
    slong i, n = j_extent(deg);
    for (i = 0; i < n; i++) arb_poly_sub_series(R + i, A + i, B + i, N, g_prec);
}

static void
j8_neg(JP R, JP A, int deg)
{
    slong i, n = j_extent(deg);
    for (i = 0; i < n; i++) arb_poly_neg(R + i, A + i);
}

static void
j8_smul(JP R, JP A, const arb_t c, int deg)
{
    slong i, n = j_extent(deg);
    for (i = 0; i < n; i++) arb_poly_scalar_mul(R + i, A + i, c, g_prec);
}

static void
j8_sdiv(JP R, JP A, const arb_t c, int deg)
{
    slong i, n = j_extent(deg);
    for (i = 0; i < n; i++) arb_poly_scalar_div(R + i, A + i, c, g_prec);
}

static void
j8_smul_si(JP R, JP A, slong k, int deg)
{
    slong i, n = j_extent(deg);
    for (i = 0; i < n; i++) arb_poly_scalar_mul_si(R + i, A + i, k, g_prec);
}

static void
j8_poly_div_si(arb_poly_t r, const arb_poly_t a, slong c)
{
    slong i, len = arb_poly_length(a);
    arb_poly_fit_length(r, len);
    for (i = 0; i < len; i++) arb_div_si(r->coeffs + i, a->coeffs + i, c, g_prec);
    _arb_poly_set_length(r, len);
    _arb_poly_normalise(r);
}

static void
j8_div_si(JP R, JP A, slong k, int deg)
{
    slong i, n = j_extent(deg);
    for (i = 0; i < n; i++) j8_poly_div_si(R + i, A + i, k);
}

/* R = -A + c (scalar added to the degree-0 coefficient) */
static void
j8_neg_add_scalar(JP R, JP A, const arb_t c, int deg)
{
    slong i, n = j_extent(deg);
    for (i = 0; i < n; i++) arb_poly_neg(R + i, A + i);
    {
        arb_t t;
        arb_init(t);
        arb_poly_get_coeff_arb(t, R + 0, 0);
        arb_add(t, t, c, g_prec);
        arb_poly_set_coeff_arb(R + 0, 0, t);
        arb_clear(t);
    }
}

/* R = A * B truncated at spatial degree deg and time N (A, B, R jets) */
static void
j8_mul(JP R, const JP A, const JP B, int deg, slong N)
{
    int k, i, m, p;
    arb_poly_struct *T0 = g_jscr + 0, *T1 = g_jscr + 1;
    for (k = 0; k <= deg; k++) {
        for (i = 0; i <= k; i++) {
            int a = i, b = k - i;
            JTab *T = &j_tab[a][b];
            for (m = 0; m < j_nmon[k]; m++) {
                int o = j_off[k] + m;
                int s = T->start[m], c = T->cnt[m];
                int have = 0;
                arb_poly_zero(T0);
                for (p = 0; p < c; p++) {
                    int ai = j_off[a] + T->pa[s + p];
                    int bi = j_off[b] + T->pb[s + p];
                    if (arb_poly_is_zero(A + ai) || arb_poly_is_zero(B + bi)) continue;
#ifdef JET_TIMING
                    { double _t0 = f8d_now();
                      arb_poly_mullow(T1, A + ai, B + bi, N, g_prec);
                      g_t_mullow += f8d_now() - _t0; g_n_mullow++;
                      _t0 = f8d_now();
                      arb_poly_add_series(T0, T0, T1, N, g_prec);
                      g_t_add += f8d_now() - _t0; }
#else
                    arb_poly_mullow(T1, A + ai, B + bi, N, g_prec);
                    arb_poly_add_series(T0, T0, T1, N, g_prec);
#endif
                    have = 1;
                }
                if (!have) {
                    if (i == 0) arb_poly_zero(R + o);
                    continue;
                }
                if (i == 0) arb_poly_set(R + o, T0);
                else arb_poly_add_series(R + o, R + o, T0, N, g_prec);
            }
        }
    }
}

/* convolution of homogeneous layer a (Xa) with layer b (Rb) into layer k=a+b */
/* result written into OUT (jet, layer k only), sum of products (no factor) */
static void
j8_conv_layer(JP OUT, const JP Xa, const JP Rb, int a, int b, slong N)
{
    int k = a + b, m, p;
    JTab *T = &j_tab[a][b];
    arb_poly_struct *T0 = g_jscr + 2, *T1 = g_jscr + 3;
    for (m = 0; m < j_nmon[k]; m++) {
        int o = j_off[k] + m;
        int s = T->start[m], c = T->cnt[m];
        int have = 0;
        arb_poly_zero(T0);
        for (p = 0; p < c; p++) {
            int ai = j_off[a] + T->pa[s + p];
            int bi = j_off[b] + T->pb[s + p];
            if (arb_poly_is_zero(Xa + ai) || arb_poly_is_zero(Rb + bi)) continue;
            arb_poly_mullow(T1, Xa + ai, Rb + bi, N, g_prec);
            arb_poly_add_series(T0, T0, T1, N, g_prec);
            have = 1;
        }
        if (have) arb_poly_set(OUT + o, T0);
        else arb_poly_zero(OUT + o);
    }
}

/*
 * power: R = A**k, kmode 0: k=-1, 1: k=-3/2, 2: k=-1/2, 3: k=+1/2
 * (mirrors local8d.Multi.power, Euler identity)
 */
static void
j8_power(JP R, JP A, int kmode, int deg, slong N)
{
    int m, j, mm;
    arb_poly_struct *inv = g_jscr + 4, *rs = g_jscr + 5, *u0 = g_jscr + 6;
    arb_poly_struct *T0 = g_jscr + 7;
    JP part = g_jpool + (g_jn++) * JN;
    arb_t fac;
    arb_init(fac);

    arb_poly_inv_series(inv, A + 0, N, g_prec);
    if (kmode == 0) arb_poly_set(u0, inv);
    else if (kmode == 1) {
        arb_poly_rsqrt_series(rs, A + 0, N, g_prec);
        arb_poly_mullow(u0, inv, rs, N, g_prec);
    } else if (kmode == 2) arb_poly_rsqrt_series(u0, A + 0, N, g_prec);
    else arb_poly_sqrt_series(u0, A + 0, N, g_prec);

    arb_poly_set(R + 0, u0);
    for (m = 1; m <= deg; m++) {
        for (j = 1; j <= m; j++) {
            /* part = conv(A layer j, R layer m-j) * factor ((k+1)j - m) */
            /* factor as exact arb (or si for kmode 0) */
            if (kmode == 0) {
                slong ci = -m;
                j8_conv_layer(part, A, R, j, m - j, N);
                for (mm = 0; mm < j_nmon[m]; mm++) {
                    int o = j_off[m] + mm;
                    arb_poly_scalar_mul_si(part + o, part + o, ci, g_prec);
                }
            } else {
                if (kmode == 1) { arb_set_si(fac, -j); arb_mul_2exp_si(fac, fac, -1); }
                else if (kmode == 2) { arb_set_si(fac, j); arb_mul_2exp_si(fac, fac, -1); }
                else { arb_set_si(fac, 3 * j); arb_mul_2exp_si(fac, fac, -1); }
                arb_sub_si(fac, fac, m, g_prec);
                j8_conv_layer(part, A, R, j, m - j, N);
                for (mm = 0; mm < j_nmon[m]; mm++) {
                    int o = j_off[m] + mm;
                    arb_poly_scalar_mul(part + o, part + o, fac, g_prec);
                }
            }
            for (mm = 0; mm < j_nmon[m]; mm++) {
                int o = j_off[m] + mm;
                if (j == 1) arb_poly_set(R + o, part + o);
                else arb_poly_add_series(R + o, R + o, part + o, N, g_prec);
            }
        }
        /* u[m] = acc * inv / m */
        for (mm = 0; mm < j_nmon[m]; mm++) {
            int o = j_off[m] + mm;
            arb_poly_mullow(T0, R + o, inv, N, g_prec);
            j8_poly_div_si(R + o, T0, m);
        }
    }
    arb_clear(fac);
}

/* jet with only the degree-0 coefficient given (Multi.const(c)) */
static void
j8_const(JP R, const arb_poly_t c, int deg, slong N)
{
    slong i, n = j_extent(deg);
    (void) N;
    for (i = 0; i < n; i++) arb_poly_zero(R + i);
    arb_poly_set(R + 0, c);
}

/* R = sin(A) or cos(A) (local8d.Multi.sin / Multi.cos, degree <= 3) */
static void
j8_sincos(JP R, JP A, int deg, slong N, int is_cos)
{
    arb_poly_struct *s0 = g_jscr + 10, *c0 = g_jscr + 11;
    JP d = g_jpool + (g_jn++) * JN;
    JP cs0 = g_jpool + (g_jn++) * JN;
    JP d2 = g_jpool + (g_jn++) * JN;
    JP T = g_jpool + (g_jn++) * JN;
    JP base = g_jpool + (g_jn++) * JN;
    JP T2 = g_jpool + (g_jn++) * JN;
    JP d3 = g_jpool + (g_jn++) * JN;
    JP T3 = g_jpool + (g_jn++) * JN;
    JP tmpj = g_jpool + (g_jn++) * JN;
    slong i, n = j_extent(deg);
    arb_t half;
    arb_init(half);
    arb_set_d(half, 0.5);

    arb_poly_sin_series(s0, A + 0, N, g_prec);
    arb_poly_cos_series(c0, A + 0, N, g_prec);

    /* d = A with degree-0 layer zeroed */
    for (i = 0; i < n; i++) arb_poly_zero(d + i);
    for (i = 1; i < n; i++) arb_poly_set(d + i, A + i);
    j8_mul(d2, d, d, deg, N);

    if (!is_cos) {
        /* out = const(s0) - (const(s0)*d2)*0.5 + const(c0)*d - (const(c0)*d3)/6 */
        j8_const(cs0, s0, deg, N);
        j8_mul(T, cs0, d2, deg, N);
        j8_smul(T, T, half, deg);
        j8_sub(base, cs0, T, deg, N);                 /* const(s0) - ... */
        j8_const(cs0, c0, deg, N);
        j8_mul(T2, cs0, d, deg, N);
        j8_add(tmpj, base, T2, deg, N);               /* + const(c0)*d */
        j8_mul(d3, d2, d, deg, N);
        j8_mul(T3, cs0, d3, deg, N);
        j8_div_si(T3, T3, 6, deg);
        j8_sub(R, tmpj, T3, deg, N);
    } else {
        /* out = const(c0) - (const(c0)*d2)*0.5 - const(s0)*d + (const(s0)*d3)/6 */
        j8_const(cs0, c0, deg, N);
        j8_mul(T, cs0, d2, deg, N);
        j8_smul(T, T, half, deg);
        j8_sub(base, cs0, T, deg, N);                 /* const(c0) - ... */
        j8_const(cs0, s0, deg, N);
        j8_mul(T2, cs0, d, deg, N);
        j8_sub(tmpj, base, T2, deg, N);               /* - const(s0)*d */
        j8_mul(d3, d2, d, deg, N);
        j8_mul(T3, cs0, d3, deg, N);
        j8_div_si(T3, T3, 6, deg);
        j8_add(R, tmpj, T3, deg, N);
    }
    arb_clear(half);
}

/* -------------------------------------------------- vecfield8_direct on jets */
static void
j8_vecfield(JP *OUT, JP *Y, const Fr *fr, int deg, slong N)
{
    JP a = Y[0], b = Y[1], c = Y[2], pa = Y[3], pb = Y[4], pc = Y[5], z = Y[6], ph = Y[7];
    JP v;
    JP t;
    JP t2;
    JP r;
    JP co;
    JP si;
    JP M0;
    JP t3;
    JP t4;
    JP M1;
    JP M2;
    JP a2;
    JP b2;
    JP c2;
    JP bc;
    JP I33;
    JP iI;
    JP ia;
    JP ic;
    JP ia2;
    JP ic2;
    JP u3;
    JP K1;
    JP u1;
    JP t5;
    JP t6;
    JP K2;
    JP u2;
    JP pi2;
    JP pi3;
    JP qd1;
    JP A2;
    JP A3;
    JP A23;
    JP qd2;
    JP qd3;
    JP K;
    JP S1;
    JP K2s;
    JP S1s;
    JP dHa;
    JP dHb;
    JP ia2_ic3;
    JP dHc;
    JP s13;
    JP s23;
    JP g13_3;
    JP g23_3;
    JP Ua;
    JP Ub;
    JP Uc;
    JP pd1;
    JP pd2;
    JP pd3;
    JP om3;
    JP Md0;
    JP Md1;
    JP Md2;
    JP zdot;
    JP ephi0;
    JP ephi1;
    JP ephi2;
    JP phidot;
    JP dd13;
    JP dd23;
    JP invr;
    arb_t cn;

#define JADD(r_, a_, b_) j8_add(r_, a_, b_, deg, N)
#define JSUB(r_, a_, b_) j8_sub(r_, a_, b_, deg, N)
#define JMUL(r_, a_, b_) j8_mul(r_, a_, b_, deg, N)
#define JNEG(r_, a_) j8_neg(r_, a_, deg)
#define JSM(r_, a_, c_) j8_smul(r_, a_, c_, deg)
#define JSD(r_, a_, c_) j8_sdiv(r_, a_, c_, deg)
#define JSMSI(r_, a_, k_) j8_smul_si(r_, a_, k_, deg)
#define JSDIVSI(r_, a_, k_) j8_div_si(r_, a_, k_, deg)
#define JPOW(r_, a_, m_) j8_power(r_, a_, m_, deg, N)
#define JSIN(r_, a_) j8_sincos(r_, a_, deg, N, 0)
#define JCOS(r_, a_) j8_sincos(r_, a_, deg, N, 1)

    arb_init(cn);

    /* r = sqrt(mu*mu - z*z)  ->  _sqrt(fr.mu * fr.mu - z * z) */
    JNEW(t); JMUL(t, z, z);
    /* Multi.__rsub__: (-z*z) + mu2  (j8_neg_add_scalar computes -A + c) */
    JNEW(t2); j8_neg_add_scalar(t2, t, fr->mu2, deg);
    JNEW(r); JPOW(r, t2, 3);             /* k = +1/2 */

    JNEW(co); JCOS(co, ph);
    JNEW(si); JSIN(si, ph);

    /* M0 = r*(co*f1[0] + si*f2[0]) + z*f3[0] */
    JNEW(M0); JNEW(t); JSM(t, co, fr->f1[0]); JNEW(t2); JSM(t2, si, fr->f2[0]);
    JNEW(t3); JADD(t3, t, t2); JNEW(t4); JMUL(t4, r, t3);
    JNEW(t); JSM(t, z, fr->f3[0]); JADD(M0, t4, t);
    JNEW(M1); JNEW(t); JSM(t, co, fr->f1[1]); JNEW(t2); JSM(t2, si, fr->f2[1]);
    JNEW(t3); JADD(t3, t, t2); JNEW(t4); JMUL(t4, r, t3);
    JNEW(t); JSM(t, z, fr->f3[1]); JADD(M1, t4, t);
    JNEW(M2); JNEW(t); JSM(t, co, fr->f1[2]); JNEW(t2); JSM(t2, si, fr->f2[2]);
    JNEW(t3); JADD(t3, t, t2); JNEW(t4); JMUL(t4, r, t3);
    JNEW(t); JSM(t, z, fr->f3[2]); JADD(M2, t4, t);

    JNEW(a2); JMUL(a2, a, a);
    JNEW(b2); JMUL(b2, b, b);
    JNEW(c2); JMUL(c2, c, c);
    JNEW(bc); JMUL(bc, b, c);

    /* I33 = mu12*a2 + mu3*(b2 + c2) */
    JNEW(I33); JNEW(t); JSM(t, a2, fr->mu12); JNEW(t2); JADD(t2, b2, c2);
    JNEW(t3); JSM(t3, t2, fr->mu3); JADD(I33, t, t3);

    JNEW(iI); JPOW(iI, I33, 0);          /* inv */
    JNEW(ia); JPOW(ia, a, 0);
    JNEW(ic); JPOW(ic, c, 0);
    JNEW(ia2); JMUL(ia2, ia, ia);
    JNEW(ic2); JMUL(ic2, ic, ic);

    /* (ib = _inv(b + b) unused in the Python source; omitted) */

    JNEW(u3); JMUL(u3, M2, iI);

    /* K1 = ia2 * ic2 / (mu12*mu3) */
    JNEW(K1); JNEW(t); JMUL(t, ia2, ic2); JSD(K1, t, fr->mu12mu3);

    /* u1 = ((mu12*a2 + mu3*b2)*M0 + (mu3*bc)*M1) * K1 */
    JNEW(u1); JNEW(t); JSM(t, a2, fr->mu12); JNEW(t2); JSM(t2, b2, fr->mu3);
    JNEW(t3); JADD(t3, t, t2); JNEW(t4); JMUL(t4, t3, M0);
    JNEW(t5); JSM(t5, bc, fr->mu3); JNEW(t6); JMUL(t6, t5, M1);
    JNEW(t); JADD(t, t4, t6); JMUL(u1, t, K1);

    /* K2 = ia2 * ic / mu12 */
    JNEW(K2); JNEW(t); JMUL(t, ia2, ic); JSD(K2, t, fr->mu12);

    /* u2 = (b*M0 + c*M1) * K2 */
    JNEW(u2); JNEW(t); JMUL(t, b, M0); JNEW(t2); JMUL(t2, c, M1);
    JNEW(t3); JADD(t3, t, t2); JMUL(u2, t3, K2);

    /* pi1 = pa */
    /* pi2 = pb + (mu3*c)*u3 ; pi3 = pc - (mu3*b)*u3 */
    JNEW(pi2); JNEW(t); JSM(t, c, fr->mu3); JNEW(t2); JMUL(t2, t, u3); JADD(pi2, pb, t2);
    JNEW(pi3); JNEW(t); JSM(t, b, fr->mu3); JNEW(t2); JMUL(t2, t, u3); JSUB(pi3, pc, t2);

    /* qd1 = pi1 / mu12 */
    JNEW(qd1); JSD(qd1, pa, fr->mu12);

    /* A2 = (mu12*a2 + mu3*c2)*ia2 / (mu3*mu12) */
    JNEW(A2); JNEW(t); JSM(t, a2, fr->mu12); JNEW(t2); JSM(t2, c2, fr->mu3);
    JNEW(t3); JADD(t3, t, t2); JNEW(t4); JMUL(t4, t3, ia2); JSD(A2, t4, fr->mu3mu12);
    /* A3 = (mu12*a2 + mu3*b2)*ia2 / (mu3*mu12) */
    JNEW(A3); JNEW(t); JSM(t, a2, fr->mu12); JNEW(t2); JSM(t2, b2, fr->mu3);
    JNEW(t3); JADD(t3, t, t2); JNEW(t4); JMUL(t4, t3, ia2); JSD(A3, t4, fr->mu3mu12);
    /* A23 = (-2*bc)*ia2 / mu12 */
    JNEW(A23); JNEW(t); JSMSI(t, bc, -2); JNEW(t2); JMUL(t2, t, ia2); JSD(A23, t2, fr->mu12);

    /* qd2 = A2*pi2 + A23*pi3/2 ; qd3 = A23*pi2/2 + A3*pi3 */
    JNEW(qd2); JNEW(t); JMUL(t, A2, pi2); JNEW(t2); JMUL(t2, A23, pi3);
    JSDIVSI(t2, t2, 2); JADD(qd2, t, t2);
    JNEW(qd3); JNEW(t); JMUL(t, A23, pi2); JSDIVSI(t, t, 2);
    JNEW(t2); JMUL(t2, A3, pi3); JADD(qd3, t, t2);

    /* K = M2 - b*pc + c*pb */
    JNEW(K); JNEW(t); JMUL(t, b, pc); JNEW(t2); JSUB(t2, M2, t);
    JNEW(t); JMUL(t, c, pb); JADD(K, t2, t);
    /* S1 = M0*b + M1*c */
    JNEW(S1); JNEW(t); JMUL(t, M0, b); JNEW(t2); JMUL(t2, M1, c); JADD(S1, t, t2);
    JNEW(K2s); JMUL(K2s, K, K);
    JNEW(S1s); JMUL(S1s, S1, S1);

    /* dHa = -(S1s + c2*K2s) * (ia2*ia) * ic2 / mu12 */
    JNEW(dHa); JNEW(t); JMUL(t, c2, K2s); JNEW(t2); JADD(t2, S1s, t);
    JNEW(t); JNEG(t, t2); JNEW(t2); JMUL(t2, ia2, ia); JNEW(t3); JMUL(t3, t, t2);
    JNEW(t); JMUL(t, t3, ic2); JSD(dHa, t, fr->mu12);

    /* dHb = (M0*S1 - (c2*pc)*K) * ia2 * ic2 / mu12 */
    JNEW(dHb); JNEW(t); JMUL(t, M0, S1); JNEW(t2); JMUL(t2, c2, pc);
    JNEW(t3); JMUL(t3, t2, K); JNEW(t4); JSUB(t4, t, t3);
    JNEW(t5); JMUL(t5, t4, ia2); JNEW(t6); JMUL(t6, t5, ic2); JSD(dHb, t6, fr->mu12);

    /* ia2_ic3 = ia2 * ic2 * ic */
    JNEW(ia2_ic3); JNEW(t); JMUL(t, ia2, ic2); JMUL(ia2_ic3, t, ic);

    /* dHc = -(mu12*a2*(M0*M0) + (mu3*M0*b)*S1 - (mu3*c2*c)*pb*K) * ia2_ic3 / (mu12*mu3) */
    JNEW(dHc); JNEW(t); JMUL(t, M0, M0); JNEW(t2); JSM(t2, a2, fr->mu12);
    JNEW(t3); JMUL(t3, t2, t);
    JNEW(t); JSM(t, M0, fr->mu3); JNEW(t2); JMUL(t2, t, b); JNEW(t4); JMUL(t4, t2, S1);
    JNEW(t); JADD(t, t3, t4);
    JNEW(t2); JSM(t2, c2, fr->mu3); JNEW(t3); JMUL(t3, t2, c);
    JNEW(t2); JMUL(t2, t3, pb); JNEW(t3); JMUL(t3, t2, K);
    JNEW(t2); JSUB(t2, t, t3); JNEW(t); JNEG(t, t2);
    JNEW(t2); JMUL(t2, t, ia2_ic3); JSD(dHc, t2, fr->mu12mu3);

    /* dd13 = c13*a - b ; dd23 = c23*a + b ; s13 = dd13^2 + c2 ; s23 = dd23^2 + c2 */
    JNEW(dd13); JNEW(t); JSM(t, a, fr->c13); JSUB(dd13, t, b);
    JNEW(dd23); JNEW(t); JSM(t, a, fr->c23); JADD(dd23, t, b);
    JNEW(s13); JNEW(t); JMUL(t, dd13, dd13); JADD(s13, t, c2);
    JNEW(s23); JNEW(t); JMUL(t, dd23, dd23); JADD(s23, t, c2);
    JNEW(g13_3); JPOW(g13_3, s13, 1);    /* k = -3/2 */
    JNEW(g23_3); JPOW(g23_3, s23, 1);

    /* Ua = -m1m2*ia2 - (m1m3*c13)*dd13*g13_3 - (m2m3*c23)*dd23*g23_3 */
    JNEW(Ua); { arb_t nm; arb_init(nm); arb_neg(nm, fr->m1m2); JSM(Ua, ia2, nm); arb_clear(nm); }
    JNEW(t); { arb_t pc_; arb_init(pc_); arb_mul(pc_, fr->m1m3, fr->c13, g_prec);
        JSM(t, dd13, pc_); arb_clear(pc_); }
    JNEW(t2); JMUL(t2, t, g13_3); JSUB(Ua, Ua, t2);
    JNEW(t); { arb_t pc_; arb_init(pc_); arb_mul(pc_, fr->m2m3, fr->c23, g_prec);
        JSM(t, dd23, pc_); arb_clear(pc_); }
    JNEW(t2); JMUL(t2, t, g23_3); JSUB(Ua, Ua, t2);

    /* Ub = (m1m3*dd13)*g13_3 - (m2m3*dd23)*g23_3 */
    JNEW(Ub); JNEW(t); JSM(t, dd13, fr->m1m3); JNEW(t2); JMUL(t2, t, g13_3);
    JNEW(t); JSM(t, dd23, fr->m2m3); JNEW(t3); JMUL(t3, t, g23_3);
    JSUB(Ub, t2, t3);

    /* Uc = -c * (m1m3*g13_3 + m2m3*g23_3) */
    JNEW(Uc); JNEW(t); JSM(t, g13_3, fr->m1m3); JNEW(t2); JSM(t2, g23_3, fr->m2m3);
    JNEW(t3); JADD(t3, t, t2); JNEW(t); JNEG(t, c); JMUL(Uc, t, t3);

    /* pd1 = -dHa + Ua ; pd2 = -dHb + Ub ; pd3 = -dHc + Uc */
    JNEW(pd1); JNEW(t); JNEG(t, dHa); JADD(pd1, t, Ua);
    JNEW(pd2); JNEW(t); JNEG(t, dHb); JADD(pd2, t, Ub);
    JNEW(pd3); JNEW(t); JNEG(t, dHc); JADD(pd3, t, Uc);

    /* om3 = u3 - ((-mu3*c)*qd2 + (mu3*b)*qd3) * iI */
    JNEW(om3); JNEW(t); arb_neg(cn, fr->mu3); JSM(t, c, cn); JNEW(t2); JMUL(t2, t, qd2);
    JNEW(t); JSM(t, b, fr->mu3); JNEW(t3); JMUL(t3, t, qd3); JADD(t2, t2, t3);
    JNEW(t); JMUL(t, t2, iI); JSUB(om3, u3, t);

    /* Md0 = M1*om3 - M2*u2 ; Md1 = M2*u1 - M0*om3 ; Md2 = M0*u2 - M1*u1 */
    JNEW(Md0); JNEW(t); JMUL(t, M1, om3); JNEW(t2); JMUL(t2, M2, u2); JSUB(Md0, t, t2);
    JNEW(Md1); JNEW(t); JMUL(t, M2, u1); JNEW(t2); JMUL(t2, M0, om3); JSUB(Md1, t, t2);
    JNEW(Md2); JNEW(t); JMUL(t, M0, u2); JNEW(t2); JMUL(t2, M1, u1); JSUB(Md2, t, t2);

    /* zdot = Md0*f3[0] + Md1*f3[1] + Md2*f3[2] */
    JNEW(zdot); JNEW(t); JSM(t, Md0, fr->f3[0]); JNEW(t2); JSM(t2, Md1, fr->f3[1]);
    JNEW(t3); JADD(t3, t, t2); JNEW(t); JSM(t, Md2, fr->f3[2]); JADD(zdot, t3, t);

    /* ephi0 = co*f2[0] - si*f1[0] (etc.) */
    JNEW(ephi0); JNEW(t); JSM(t, co, fr->f2[0]); JNEW(t2); JSM(t2, si, fr->f1[0]); JSUB(ephi0, t, t2);
    JNEW(ephi1); JNEW(t); JSM(t, co, fr->f2[1]); JNEW(t2); JSM(t2, si, fr->f1[1]); JSUB(ephi1, t, t2);
    JNEW(ephi2); JNEW(t); JSM(t, co, fr->f2[2]); JNEW(t2); JSM(t2, si, fr->f1[2]); JSUB(ephi2, t, t2);

    /* phidot = (Md0*ephi0 + Md1*ephi1 + Md2*ephi2) * _inv(r) */
    JNEW(invr); JPOW(invr, r, 0);
    JNEW(phidot); JNEW(t); JMUL(t, Md0, ephi0); JNEW(t2); JMUL(t2, Md1, ephi1);
    JNEW(t3); JADD(t3, t, t2); JNEW(t); JMUL(t, Md2, ephi2); JNEW(t2); JADD(t2, t3, t);
    JMUL(phidot, t2, invr);

    OUT[0] = qd1; OUT[1] = qd2; OUT[2] = qd3;
    OUT[3] = pd1; OUT[4] = pd2; OUT[5] = pd3;
    OUT[6] = zdot; OUT[7] = phidot;

#undef JADD
#undef JSUB
#undef JMUL
#undef JNEG
#undef JSM
#undef JSD
#undef JSMSI
#undef JSDIVSI
#undef JPOW
#undef JSIN
#undef JCOS
    arb_clear(cn);
}
