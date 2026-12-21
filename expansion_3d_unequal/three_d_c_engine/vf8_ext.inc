/*
 * vf8_ext.inc -- the 17D polynomial extended field of chart8d.vecfield8_ext
 * and the Picard time-Taylor loop of valid8d.series_ext, instantiated for
 * arb_series (SER_ARB) and acb_series (SER_ACB).
 *
 * Every statement mirrors the Python expression order, so the FLINT calls
 * (and interval roundings) agree with the Python engine.
 */

#ifdef SER_ARB
#define SP arb_poly_struct *
#define S_ZERO(r) arb_poly_zero(r)
#define S_SET(r, a) arb_poly_set(r, a)
#define S_ADD(r, a, b, cap) arb_poly_add_series(r, a, b, cap, g_prec)
#define S_SUB(r, a, b, cap) arb_poly_sub_series(r, a, b, cap, g_prec)
#define S_MUL(r, a, b, cap) arb_poly_mullow(r, a, b, cap, g_prec)
#define S_NEG(r, a) arb_poly_neg(r, a)
#define S_SMUL(r, a, c) arb_poly_scalar_mul(r, a, c, g_prec)
#define S_SDIV(r, a, c) arb_poly_scalar_div(r, a, c, g_prec)
#define S_SMUL_SI(r, a, k) arb_poly_scalar_mul_si(r, a, k, g_prec)
#define S_INV(r, a, n) arb_poly_inv_series(r, a, n, g_prec)
#define S_RSQRT(r, a, n) arb_poly_rsqrt_series(r, a, n, g_prec)
#define S_SQRT(r, a, n) arb_poly_sqrt_series(r, a, n, g_prec)
#define S_SINCOS(r1, r2, a, n) arb_poly_sin_cos_series(r1, r2, a, n, g_prec)
#define S_COEFF_DIV_SI(res, src, c) arb_div_si(res, src, c, g_prec)
#define S_COEFF_ADD(dst, src) arb_add(dst, dst, src, g_prec)
#define S_COEFF_SET_UI(dst, u) arb_set_ui(dst, u)
#define S_COEFF_IS_ZERO(x) arb_is_zero(x)
#define S_COEFF_ABS_UPPER(out, x) up_arb(out, x)
#define S_FN(x) arb_##x
#elif defined(SER_ACB)
#define SP acb_poly_struct *
#define S_ZERO(r) acb_poly_zero(r)
#define S_SET(r, a) acb_poly_set(r, a)
#define S_ADD(r, a, b, cap) acb_poly_add_series(r, a, b, cap, g_prec)
#define S_SUB(r, a, b, cap) acb_poly_sub_series(r, a, b, cap, g_prec)
#define S_MUL(r, a, b, cap) acb_poly_mullow(r, a, b, cap, g_prec)
#define S_NEG(r, a) acb_poly_neg(r, a)
#define S_INV(r, a, n) acb_poly_inv_series(r, a, n, g_prec)
#define S_RSQRT(r, a, n) acb_poly_rsqrt_series(r, a, n, g_prec)
#define S_SQRT(r, a, n) acb_poly_sqrt_series(r, a, n, g_prec)
#define S_SINCOS(r1, r2, a, n) acb_poly_sin_cos_series(r1, r2, a, n, g_prec)
#define S_COEFF_DIV_SI(res, src, c) acb_div_si(res, src, c, g_prec)
#define S_COEFF_ADD(dst, src) acb_add(dst, dst, src, g_prec)
#define S_COEFF_SET_UI(dst, u) acb_set_ui(dst, u)
#define S_COEFF_IS_ZERO(x) acb_is_zero(x)
#define S_COEFF_ABS_UPPER(out, x) acb_abs(out, x, g_prec)
#define S_FN(x) acb_##x
#endif

/* scalar (arb) multiply/divide/add/negate on a series */
static void
S_FN(p_smul_arb)(SP r, SP a, const arb_t c)
{
#ifdef SER_ARB
    arb_poly_scalar_mul(r, a, c, g_prec);
#else
    acb_t cc;
    acb_init(cc);
    acb_set_arb(cc, c);
    acb_poly_scalar_mul(r, a, cc, g_prec);
    acb_clear(cc);
#endif
}

static void
S_FN(p_sdiv_arb)(SP r, SP a, const arb_t c)
{
#ifdef SER_ARB
    arb_poly_scalar_div(r, a, c, g_prec);
#else
    acb_t cc;
    acb_init(cc);
    acb_set_arb(cc, c);
    acb_poly_scalar_div(r, a, cc, g_prec);
    acb_clear(cc);
#endif
}

static void
S_FN(p_div_si)(SP r, SP a, slong c)
{
    slong i, len = S_FN(poly_length)(a);
    S_FN(poly_fit_length)(r, len);
    for (i = 0; i < len; i++) S_COEFF_DIV_SI(r->coeffs + i, a->coeffs + i, c);
#ifdef SER_ARB
    _arb_poly_set_length(r, len);
    _arb_poly_normalise(r);
#else
    _acb_poly_set_length(r, len);
    _acb_poly_normalise(r);
#endif
}

/* r = a + c (scalar added to the constant coefficient) */
static void
S_FN(p_add_scalar)(SP r, SP a, const arb_t c)
{
#ifdef SER_ARB
    arb_t t;
    arb_init(t);
    arb_poly_get_coeff_arb(t, a, 0);
    arb_add(t, t, c, g_prec);
    arb_poly_set(r, a);
    arb_poly_set_coeff_arb(r, 0, t);
    arb_clear(t);
#else
    acb_t t, cc;
    acb_init(t);
    acb_init(cc);
    acb_set_arb(cc, c);
    acb_poly_get_coeff_acb(t, a, 0);
    acb_add(t, t, cc, g_prec);
    acb_poly_set(r, a);
    acb_poly_set_coeff_acb(r, 0, t);
    acb_clear(t);
    acb_clear(cc);
#endif
}

/* r = a - c */
static void
S_FN(p_sub_scalar)(SP r, SP a, const arb_t c)
{
#ifdef SER_ARB
    arb_t t;
    arb_init(t);
    arb_poly_get_coeff_arb(t, a, 0);
    arb_sub(t, t, c, g_prec);
    arb_poly_set(r, a);
    arb_poly_set_coeff_arb(r, 0, t);
    arb_clear(t);
#else
    acb_t t, cc;
    acb_init(t);
    acb_init(cc);
    acb_set_arb(cc, c);
    acb_poly_get_coeff_acb(t, a, 0);
    acb_sub(t, t, cc, g_prec);
    acb_poly_set(r, a);
    acb_poly_set_coeff_acb(r, 0, t);
    acb_clear(t);
    acb_clear(cc);
#endif
}

/* integer multiply on a series (arb_series * int in Python) */
static void
S_FN(p_smul_si)(SP r, SP a, slong k)
{
#ifdef SER_ARB
    arb_poly_scalar_mul_si(r, a, k, g_prec);
#else
    acb_poly_scalar_mul_si(r, a, k, g_prec);
#endif
}

#define ADD(r, a, b) S_ADD(r, a, b, cap)
#define SUB(r, a, b) S_SUB(r, a, b, cap)
#define MUL(r, a, b) S_MUL(r, a, b, cap)
#define NEG(r, a) S_NEG(r, a)
#define SM(r, a, cc) S_FN(p_smul_arb)(r, a, cc)
#define SD(r, a, cc) S_FN(p_sdiv_arb)(r, a, cc)
#define SMSI(r, a, k) S_FN(p_smul_si)(r, a, k)
#define ADDSC(r, a, cc) S_FN(p_add_scalar)(r, a, cc)
#define SUBSC(r, a, cc) S_FN(p_sub_scalar)(r, a, cc)
#define DSZ(r, a, k) S_FN(p_div_si)(r, a, k)
#define COEF_DIV_SI(r, c, k) S_COEFF_DIV_SI(r->coeffs + c, r->coeffs + c, k)

/* out = vecfield8_ext(in) for 17 series (in/out arrays of polys), cap = ctx.cap */
static void
S_FN(vf8ext)(SP out, SP in, const Fr *fr, slong cap, SP pool)
{
    int np = 0;
    SP a = in + 0;
    SP b = in + 1;
    SP c = in + 2;
    SP pa = in + 3;
    SP pb = in + 4;
    SP pc = in + 5;
    SP z = in + 6;
    SP ph = in + 7;
    SP wa = in + 8;
    SP wc = in + 9;
    SP wI = in + 10;
    SP g13 = in + 11;
    SP g23 = in + 12;
    SP r = in + 13;
    SP wr = in + 14;
    SP sn = in + 15;
    SP cs = in + 16;
    SP v;
    SP M0;
    SP t;
    SP t2;
    SP t3;
    SP t4;
    SP M1;
    SP M2;
    SP I33;
    SP u1;
    SP u2;
    SP u3;
    SP pi2;
    SP pi3;
    SP qd1;
    SP qd2;
    SP qd3;
    SP K1;
    SP N1;
    SP du1_da;
    SP du1_db;
    SP du1_dc;
    SP K2;
    SP N2;
    SP du2_da;
    SP du2_db;
    SP du2_dc;
    SP K1u;
    SP du3_da;
    SP du3_db;
    SP du3_dc;
    SP gH1_a;
    SP gH1_b;
    SP gH1_c;
    SP C2;
    SP C3;
    SP A2;
    SP A3;
    SP A23;
    SP dA2_da;
    SP dA2_db;
    SP dA2_dc;
    SP dA3_da;
    SP dA3_db;
    SP dA3_dc;
    SP dA23_da;
    SP dA23_db;
    SP dA23_dc;
    SP g13_3;
    SP g23_3;
    SP dU_da;
    SP dU_db;
    SP dU_dc;
    SP pd1;
    SP pd2;
    SP pd3;
    SP om3;
    SP Md0;
    SP Md1;
    SP Md2;
    SP zdot;
    SP ephi0;
    SP ephi1;
    SP ephi2;
    SP phidot;
    SP wa_d;
    SP wc_d;
    SP I33_d;
    SP wI_d;
    SP s13_d;
    SP s23_d;
    SP g13_d;
    SP g23_d;
    SP r_d;
    SP wr_d;
    SP sn_d;
    SP cs_d;
    SP dpi2[3];
    SP dpi3[3];
    SP dH2[3];
    SP pi1;
    SP om1;
    SP om2;
    int k;
#define NEWP(v) v = pool + (np++)


    /* M0..M2 = r * (cs * f1[i] + sn * f2[i]) + z * f3[i] */
    NEWP(M0); NEWP(t); SM(t, cs, fr->f1[0]); NEWP(t2); SM(t2, sn, fr->f2[0]);
    NEWP(t3); ADD(t3, t, t2); NEWP(t4); MUL(t4, r, t3);
    NEWP(t); SM(t, z, fr->f3[0]); ADD(M0, t4, t);
    NEWP(M1); NEWP(t); SM(t, cs, fr->f1[1]); NEWP(t2); SM(t2, sn, fr->f2[1]);
    NEWP(t3); ADD(t3, t, t2); NEWP(t4); MUL(t4, r, t3);
    NEWP(t); SM(t, z, fr->f3[1]); ADD(M1, t4, t);
    NEWP(M2); NEWP(t); SM(t, cs, fr->f1[2]); NEWP(t2); SM(t2, sn, fr->f2[2]);
    NEWP(t3); ADD(t3, t, t2); NEWP(t4); MUL(t4, r, t3);
    NEWP(t); SM(t, z, fr->f3[2]); ADD(M2, t4, t);

    /* I33 = mu12 * a * a + mu3 * (b * b + c * c) */
    NEWP(I33); NEWP(t); SM(t, a, fr->mu12); NEWP(t2); MUL(t2, t, a);
    NEWP(t); MUL(t, b, b); NEWP(t3); MUL(t3, c, c); NEWP(t4); ADD(t4, t, t3);
    NEWP(t); SM(t, t4, fr->mu3); ADD(I33, t2, t);

    /* u1 = ((mu12*a*a + mu3*b*b) * M0 + mu3*b*c*M1) * wa*wa*wc*wc / (mu12*mu3) */
    NEWP(u1); NEWP(t); SM(t, a, fr->mu12); NEWP(t2); MUL(t2, t, a);
    NEWP(t); SM(t, b, fr->mu3); NEWP(t3); MUL(t3, t, b); NEWP(t4); ADD(t4, t2, t3);
    NEWP(t); MUL(t, t4, M0); NEWP(t2); SM(t2, b, fr->mu3); NEWP(t3); MUL(t3, t2, c);
    NEWP(t4); MUL(t4, t3, M1); ADD(t, t, t4);
    NEWP(t2); MUL(t2, t, wa); NEWP(t3); MUL(t3, t2, wa); NEWP(t4); MUL(t4, t3, wc);
    NEWP(t); MUL(t, t4, wc); SD(u1, t, fr->mu12mu3);

    /* u2 = (b * M0 + c * M1) * wa * wa * wc / mu12 */
    NEWP(u2); NEWP(t); MUL(t, b, M0); NEWP(t2); MUL(t2, c, M1); NEWP(t3); ADD(t3, t, t2);
    NEWP(t); MUL(t, t3, wa); NEWP(t2); MUL(t2, t, wa); NEWP(t3); MUL(t3, t2, wc);
    SD(u2, t3, fr->mu12);

    /* u3 = M2 * wI */
    NEWP(u3); MUL(u3, M2, wI);

    pi1 = pa;

    /* pi2 = pb - (-mu3 * c) * u3 ; pi3 = pc - (mu3 * b) * u3 */
    NEWP(pi2); NEWP(t); { arb_t nm; arb_init(nm); arb_neg(nm, fr->mu3);
        SM(t, c, nm); arb_clear(nm); }
    NEWP(t2); MUL(t2, t, u3); SUB(pi2, pb, t2);
    NEWP(pi3); NEWP(t); SM(t, b, fr->mu3); NEWP(t2); MUL(t2, t, u3); SUB(pi3, pc, t2);

    /* qd1 = pi1 / mu12 */
    NEWP(qd1); SD(qd1, pi1, fr->mu12);

    /* qd2 = ((I33 - mu3*b*b) * pi2 - mu3*b*c * pi3) * wa * wa / (mu3*mu12) */
    NEWP(qd2); NEWP(t); SM(t, b, fr->mu3); NEWP(t2); MUL(t2, t, b);
    NEWP(t); SUB(t, I33, t2); NEWP(t2); MUL(t2, t, pi2);
    NEWP(t); SM(t, b, fr->mu3); NEWP(t3); MUL(t3, t, c); NEWP(t); MUL(t, t3, pi3);
    NEWP(t3); SUB(t3, t2, t);
    NEWP(t); MUL(t, t3, wa); NEWP(t2); MUL(t2, t, wa); SD(qd2, t2, fr->mu3mu12);

    /* qd3 = (-mu3*b*c * pi2 + (I33 - mu3*c*c) * pi3) * wa * wa / (mu3*mu12) */
    NEWP(qd3); NEWP(t); { arb_t nm; arb_init(nm); arb_neg(nm, fr->mu3);
        SM(t, b, nm); arb_clear(nm); }
    NEWP(t2); MUL(t2, t, c); NEWP(t); MUL(t, t2, pi2);
    NEWP(t2); SM(t2, c, fr->mu3); NEWP(t3); MUL(t3, t2, c);
    NEWP(t2); SUB(t2, I33, t3); NEWP(t3); MUL(t3, t2, pi3);
    NEWP(t2); ADD(t2, t, t3);
    NEWP(t); MUL(t, t2, wa); NEWP(t3); MUL(t3, t, wa); SD(qd3, t3, fr->mu3mu12);

    /* K1 = wa*wa*wc*wc / (mu12*mu3) */
    NEWP(K1); NEWP(t); MUL(t, wa, wa); NEWP(t2); MUL(t2, t, wc);
    NEWP(t3); MUL(t3, t2, wc); SD(K1, t3, fr->mu12mu3);

    /* N1 = (mu12*a*a + mu3*b*b) * M0 + mu3*b*c * M1 */
    NEWP(N1); NEWP(t); SM(t, a, fr->mu12); NEWP(t2); MUL(t2, t, a);
    NEWP(t); SM(t, b, fr->mu3); NEWP(t3); MUL(t3, t, b); NEWP(t4); ADD(t4, t2, t3);
    NEWP(t); MUL(t, t4, M0); NEWP(t2); SM(t2, b, fr->mu3); NEWP(t3); MUL(t3, t2, c);
    NEWP(t4); MUL(t4, t3, M1); ADD(N1, t, t4);

    /* du1_da = 2*mu12*a*M0*K1 + N1 * (-2*K1*wa) */
    NEWP(du1_da); NEWP(t); { arb_t s2; arb_init(s2); arb_mul_ui(s2, fr->mu12, 2, g_prec);
        SM(t, a, s2); arb_clear(s2); }
    NEWP(t2); MUL(t2, t, M0); NEWP(t); MUL(t, t2, K1);
    NEWP(t2); SMSI(t2, K1, -2); NEWP(t3); MUL(t3, t2, wa); NEWP(t4); MUL(t4, N1, t3);
    ADD(du1_da, t, t4);

    /* du1_db = (2*mu3*b*M0 + mu3*c*M1) * K1 */
    NEWP(du1_db); NEWP(t); { arb_t s2; arb_init(s2); arb_mul_ui(s2, fr->mu3, 2, g_prec);
        SM(t, b, s2); arb_clear(s2); }
    NEWP(t2); MUL(t2, t, M0); NEWP(t); SM(t, c, fr->mu3); NEWP(t3); MUL(t3, t, M1);
    NEWP(t); ADD(t, t2, t3); MUL(du1_db, t, K1);

    /* du1_dc = (mu3*b*M1) * K1 + N1 * (-2*K1*wc) */
    NEWP(du1_dc); NEWP(t); SM(t, b, fr->mu3); NEWP(t2); MUL(t2, t, M1);
    NEWP(t); MUL(t, t2, K1);
    NEWP(t2); SMSI(t2, K1, -2); NEWP(t3); MUL(t3, t2, wc); NEWP(t4); MUL(t4, N1, t3);
    ADD(du1_dc, t, t4);

    /* K2 = wa*wa*wc / mu12 */
    NEWP(K2); NEWP(t); MUL(t, wa, wa); NEWP(t2); MUL(t2, t, wc); SD(K2, t2, fr->mu12);

    /* N2 = b*M0 + c*M1 */
    NEWP(N2); NEWP(t); MUL(t, b, M0); NEWP(t2); MUL(t2, c, M1); ADD(N2, t, t2);

    /* du2_da = N2 * (-2*K2*wa) ; du2_db = M0*K2 ; du2_dc = M1*K2 + N2*(-K2*wc) */
    NEWP(du2_da); NEWP(t); SMSI(t, K2, -2); NEWP(t2); MUL(t2, t, wa); MUL(du2_da, N2, t2);
    NEWP(du2_db); MUL(du2_db, M0, K2);
    NEWP(du2_dc); NEWP(t); MUL(t, M1, K2); NEWP(t2); NEG(t2, K2); NEWP(t3); MUL(t3, t2, wc);
    NEWP(t4); MUL(t4, N2, t3); ADD(du2_dc, t, t4);

    /* du3_da/b/c = M2 * (-wI*wI) * (2*mu*var) */
    NEWP(t); NEG(t, wI); NEWP(t2); MUL(t2, t, wI); NEWP(K1u); MUL(K1u, M2, t2);
    NEWP(du3_da); NEWP(t); { arb_t s2; arb_init(s2); arb_mul_ui(s2, fr->mu12, 2, g_prec);
        SM(t, a, s2); arb_clear(s2); } MUL(du3_da, K1u, t);
    NEWP(du3_db); NEWP(t); { arb_t s2; arb_init(s2); arb_mul_ui(s2, fr->mu3, 2, g_prec);
        SM(t, b, s2); arb_clear(s2); } MUL(du3_db, K1u, t);
    NEWP(du3_dc); NEWP(t); { arb_t s2; arb_init(s2); arb_mul_ui(s2, fr->mu3, 2, g_prec);
        SM(t, c, s2); arb_clear(s2); } MUL(du3_dc, K1u, t);

    /* gH1_a/b/c = (M0*du1 + M1*du2 + M2*du3) / 2 */
    NEWP(gH1_a); NEWP(t); MUL(t, M0, du1_da); NEWP(t2); MUL(t2, M1, du2_da);
    ADD(t, t, t2); NEWP(t2); MUL(t2, M2, du3_da); ADD(t, t, t2); DSZ(gH1_a, t, 2);
    NEWP(gH1_b); NEWP(t); MUL(t, M0, du1_db); NEWP(t2); MUL(t2, M1, du2_db);
    ADD(t, t, t2); NEWP(t2); MUL(t2, M2, du3_db); ADD(t, t, t2); DSZ(gH1_b, t, 2);
    NEWP(gH1_c); NEWP(t); MUL(t, M0, du1_dc); NEWP(t2); MUL(t2, M1, du2_dc);
    ADD(t, t, t2); NEWP(t2); MUL(t2, M2, du3_dc); ADD(t, t, t2); DSZ(gH1_c, t, 2);

    /* C2 = mu12*a*a + mu3*c*c ; C3 = mu12*a*a + mu3*b*b */
    NEWP(C2); NEWP(t); SM(t, a, fr->mu12); NEWP(t2); MUL(t2, t, a);
    NEWP(t); SM(t, c, fr->mu3); NEWP(t3); MUL(t3, t, c); ADD(C2, t2, t3);
    NEWP(C3); NEWP(t); SM(t, a, fr->mu12); NEWP(t2); MUL(t2, t, a);
    NEWP(t); SM(t, b, fr->mu3); NEWP(t3); MUL(t3, t, b); ADD(C3, t2, t3);

    /* A2 = C2 * wa*wa / (mu3*mu12) ; A3 = C3 * wa*wa / (mu3*mu12) */
    NEWP(A2); NEWP(t); MUL(t, C2, wa); NEWP(t2); MUL(t2, t, wa); SD(A2, t2, fr->mu3mu12);
    NEWP(A3); NEWP(t); MUL(t, C3, wa); NEWP(t2); MUL(t2, t, wa); SD(A3, t2, fr->mu3mu12);
    /* A23 = -2*b*c*wa*wa / mu12 */
    NEWP(A23); NEWP(t); SMSI(t, b, -2); NEWP(t2); MUL(t2, t, c); NEWP(t); MUL(t, t2, wa);
    NEWP(t2); MUL(t2, t, wa); SD(A23, t2, fr->mu12);

    /* dA2_da = (2*mu12*a*wa*wa - 2*C2*wa*wa*wa) / (mu3*mu12) */
    NEWP(dA2_da); NEWP(t); { arb_t s2; arb_init(s2); arb_mul_ui(s2, fr->mu12, 2, g_prec);
        SM(t, a, s2); arb_clear(s2); }
    NEWP(t2); MUL(t2, t, wa); NEWP(t); MUL(t, t2, wa);
    NEWP(t2); SMSI(t2, C2, 2); NEWP(t3); MUL(t3, t2, wa); NEWP(t4); MUL(t4, t3, wa);
    NEWP(t2); MUL(t2, t4, wa); NEWP(t3); SUB(t3, t, t2); SD(dA2_da, t3, fr->mu3mu12);
    NEWP(dA2_db); S_ZERO(dA2_db);   /* 0 * a */
    /* dA2_dc = 2*mu3*c*wa*wa / (mu3*mu12) */
    NEWP(dA2_dc); NEWP(t); { arb_t s2; arb_init(s2); arb_mul_ui(s2, fr->mu3, 2, g_prec);
        SM(t, c, s2); arb_clear(s2); }
    NEWP(t2); MUL(t2, t, wa); NEWP(t); MUL(t, t2, wa); SD(dA2_dc, t, fr->mu3mu12);
    /* dA3_da = (2*mu12*a*wa*wa - 2*C3*wa*wa*wa) / (mu3*mu12) */
    NEWP(dA3_da); NEWP(t); { arb_t s2; arb_init(s2); arb_mul_ui(s2, fr->mu12, 2, g_prec);
        SM(t, a, s2); arb_clear(s2); }
    NEWP(t2); MUL(t2, t, wa); NEWP(t); MUL(t, t2, wa);
    NEWP(t2); SMSI(t2, C3, 2); NEWP(t3); MUL(t3, t2, wa); NEWP(t4); MUL(t4, t3, wa);
    NEWP(t2); MUL(t2, t4, wa); NEWP(t3); SUB(t3, t, t2); SD(dA3_da, t3, fr->mu3mu12);
    /* dA3_db = 2*mu3*b*wa*wa / (mu3*mu12) */
    NEWP(dA3_db); NEWP(t); { arb_t s2; arb_init(s2); arb_mul_ui(s2, fr->mu3, 2, g_prec);
        SM(t, b, s2); arb_clear(s2); }
    NEWP(t2); MUL(t2, t, wa); NEWP(t); MUL(t, t2, wa); SD(dA3_db, t, fr->mu3mu12);
    NEWP(dA3_dc); S_ZERO(dA3_dc);   /* 0 * a */
    /* dA23_da = 4*b*c*wa*wa*wa / mu12 */
    NEWP(dA23_da); NEWP(t); SMSI(t, b, 4); NEWP(t2); MUL(t2, t, c); NEWP(t); MUL(t, t2, wa);
    NEWP(t2); MUL(t2, t, wa); NEWP(t); MUL(t, t2, wa); SD(dA23_da, t, fr->mu12);
    /* dA23_db = -2*c*wa*wa / mu12 ; dA23_dc = -2*b*wa*wa / mu12 */
    NEWP(dA23_db); NEWP(t); SMSI(t, c, -2); NEWP(t2); MUL(t2, t, wa); NEWP(t); MUL(t, t2, wa);
    SD(dA23_db, t, fr->mu12);
    NEWP(dA23_dc); NEWP(t); SMSI(t, b, -2); NEWP(t2); MUL(t2, t, wa); NEWP(t); MUL(t, t2, wa);
    SD(dA23_dc, t, fr->mu12);

    /* dpi2 = [mu3*c*du3_da, mu3*c*du3_db, u3*mu3 + mu3*c*du3_dc] */
    NEWP(dpi2[0]); NEWP(t); SM(t, c, fr->mu3); MUL(dpi2[0], t, du3_da);
    NEWP(dpi2[1]); NEWP(t); SM(t, c, fr->mu3); MUL(dpi2[1], t, du3_db);
    NEWP(dpi2[2]); NEWP(t); SM(t, u3, fr->mu3); NEWP(t2); SM(t2, c, fr->mu3);
    NEWP(t3); MUL(t3, t2, du3_dc); ADD(dpi2[2], t, t3);
    /* dpi3 = [-mu3*b*du3_da, -u3*mu3 - mu3*b*du3_db, -mu3*b*du3_dc] */
    NEWP(dpi3[0]); NEWP(t); { arb_t nm; arb_init(nm); arb_neg(nm, fr->mu3);
        SM(t, b, nm); arb_clear(nm); } MUL(dpi3[0], t, du3_da);
    NEWP(dpi3[1]); NEWP(t); NEG(t, u3); NEWP(t2); SM(t2, t, fr->mu3);
    NEWP(t); SM(t, b, fr->mu3); NEWP(t3); MUL(t3, t, du3_db); SUB(dpi3[1], t2, t3);
    NEWP(dpi3[2]); NEWP(t); { arb_t nm; arb_init(nm); arb_neg(nm, fr->mu3);
        SM(t, b, nm); arb_clear(nm); } MUL(dpi3[2], t, du3_dc);

    /* dH2[k] = (dA2*pi2*pi2 + 2*A2*pi2*dp2 + dA3*pi3*pi3 + 2*A3*pi3*dp3
                 + dA23*pi2*pi3 + A23*dp2*pi3 + A23*pi2*dp3) / 2 */
    for (k = 0; k < 3; k++) {
        SP dA2 = (k == 0) ? dA2_da : (k == 1) ? dA2_db : dA2_dc;
        SP dA3 = (k == 0) ? dA3_da : (k == 1) ? dA3_db : dA3_dc;
        SP dA23 = (k == 0) ? dA23_da : (k == 1) ? dA23_db : dA23_dc;
        SP dp2 = dpi2[k];
        SP dp3 = dpi3[k];
        NEWP(dH2[k]);
        NEWP(t); MUL(t, dA2, pi2); NEWP(t2); MUL(t2, t, pi2);
        NEWP(t); SMSI(t, A2, 2); NEWP(t3); MUL(t3, t, pi2); NEWP(t4); MUL(t4, t3, dp2);
        ADD(t2, t2, t4);
        NEWP(t); MUL(t, dA3, pi3); NEWP(t3); MUL(t3, t, pi3); ADD(t2, t2, t3);
        NEWP(t); SMSI(t, A3, 2); NEWP(t3); MUL(t3, t, pi3); NEWP(t4); MUL(t4, t3, dp3);
        ADD(t2, t2, t4);
        NEWP(t); MUL(t, dA23, pi2); NEWP(t3); MUL(t3, t, pi3); ADD(t2, t2, t3);
        NEWP(t); MUL(t, A23, dp2); NEWP(t3); MUL(t3, t, pi3); ADD(t2, t2, t3);
        NEWP(t); MUL(t, A23, pi2); NEWP(t3); MUL(t3, t, dp3); ADD(t2, t2, t3);
        DSZ(dH2[k], t2, 2);
    }

    /* g13_3 = g13*g13*g13 ; g23_3 = g23*g23*g23 */
    NEWP(g13_3); NEWP(t); MUL(t, g13, g13); MUL(g13_3, t, g13);
    NEWP(g23_3); NEWP(t); MUL(t, g23, g23); MUL(g23_3, t, g23);

    /* dU_da = -m1m2*wa*wa - m1m3*c13*(c13*a - b)*g13_3 - m2m3*c23*(c23*a + b)*g23_3 */
    NEWP(dU_da); NEWP(t); { arb_t nm; arb_init(nm); arb_neg(nm, fr->m1m2);
        SM(t, wa, nm); arb_clear(nm); }
    NEWP(t2); MUL(t2, t, wa);
    NEWP(t); SM(t, a, fr->c13); NEWP(t3); SUB(t3, t, b);
    NEWP(t); { arb_t pc; arb_init(pc); arb_mul(pc, fr->m1m3, fr->c13, g_prec);
        NEWP(t4); SM(t4, t3, pc); arb_clear(pc); }
    NEWP(t3); MUL(t3, t4, g13_3); SUB(t2, t2, t3);
    NEWP(t); SM(t, a, fr->c23); NEWP(t3); ADD(t3, t, b);
    NEWP(t); { arb_t pc; arb_init(pc); arb_mul(pc, fr->m2m3, fr->c23, g_prec);
        NEWP(t4); SM(t4, t3, pc); arb_clear(pc); }
    NEWP(t3); MUL(t3, t4, g23_3); SUB(dU_da, t2, t3);

    /* dU_db = m1m3*(c13*a - b)*g13_3 - m2m3*(c23*a + b)*g23_3 */
    NEWP(dU_db); NEWP(t); SM(t, a, fr->c13); NEWP(t2); SUB(t2, t, b);
    NEWP(t); SM(t, t2, fr->m1m3); NEWP(t3); MUL(t3, t, g13_3);
    NEWP(t); SM(t, a, fr->c23); NEWP(t2); ADD(t2, t, b);
    NEWP(t); SM(t, t2, fr->m2m3); NEWP(t4); MUL(t4, t, g23_3);
    SUB(dU_db, t3, t4);

    /* dU_dc = -c * (m1m3*g13_3 + m2m3*g23_3) */
    NEWP(dU_dc); NEWP(t); SM(t, g13_3, fr->m1m3); NEWP(t2); SM(t2, g23_3, fr->m2m3);
    NEWP(t3); ADD(t3, t, t2); NEWP(t); NEG(t, c); MUL(dU_dc, t, t3);

    /* pd1 = -gH1_a - dH2[0] + dU_da (etc.) */
    NEWP(pd1); NEWP(t); NEG(t, gH1_a); NEWP(t2); SUB(t2, t, dH2[0]); ADD(pd1, t2, dU_da);
    NEWP(pd2); NEWP(t); NEG(t, gH1_b); NEWP(t2); SUB(t2, t, dH2[1]); ADD(pd2, t2, dU_db);
    NEWP(pd3); NEWP(t); NEG(t, gH1_c); NEWP(t2); SUB(t2, t, dH2[2]); ADD(pd3, t2, dU_dc);

    /* om1 = u1 ; om2 = u2 ; om3 = u3 - ((-mu3*c)*qd2 + (mu3*b)*qd3) * wI */
    om1 = u1; om2 = u2;
    NEWP(om3); NEWP(t); { arb_t nm; arb_init(nm); arb_neg(nm, fr->mu3);
        SM(t, c, nm); arb_clear(nm); } NEWP(t2); MUL(t2, t, qd2);
    NEWP(t); SM(t, b, fr->mu3); NEWP(t3); MUL(t3, t, qd3); ADD(t2, t2, t3);
    NEWP(t); MUL(t, t2, wI); SUB(om3, u3, t);

    /* Md0 = M1*om3 - M2*om2 ; Md1 = M2*om1 - M0*om3 ; Md2 = M0*om2 - M1*om1 */
    NEWP(Md0); NEWP(t); MUL(t, M1, om3); NEWP(t2); MUL(t2, M2, om2); SUB(Md0, t, t2);
    NEWP(Md1); NEWP(t); MUL(t, M2, om1); NEWP(t2); MUL(t2, M0, om3); SUB(Md1, t, t2);
    NEWP(Md2); NEWP(t); MUL(t, M0, om2); NEWP(t2); MUL(t2, M1, om1); SUB(Md2, t, t2);

    /* zdot = Md0*f3[0] + Md1*f3[1] + Md2*f3[2] */
    NEWP(zdot); NEWP(t); SM(t, Md0, fr->f3[0]); NEWP(t2); SM(t2, Md1, fr->f3[1]);
    ADD(t, t, t2); NEWP(t2); SM(t2, Md2, fr->f3[2]); ADD(zdot, t, t2);

    /* ephi_i = cs*f2[i] - sn*f1[i] */
    NEWP(ephi0); NEWP(t); SM(t, cs, fr->f2[0]); NEWP(t2); SM(t2, sn, fr->f1[0]); SUB(ephi0, t, t2);
    NEWP(ephi1); NEWP(t); SM(t, cs, fr->f2[1]); NEWP(t2); SM(t2, sn, fr->f1[1]); SUB(ephi1, t, t2);
    NEWP(ephi2); NEWP(t); SM(t, cs, fr->f2[2]); NEWP(t2); SM(t2, sn, fr->f1[2]); SUB(ephi2, t, t2);

    /* phidot = (Md0*ephi0 + Md1*ephi1 + Md2*ephi2) * wr */
    NEWP(phidot); NEWP(t); MUL(t, Md0, ephi0); NEWP(t2); MUL(t2, Md1, ephi1); ADD(t, t, t2);
    NEWP(t2); MUL(t2, Md2, ephi2); ADD(t, t, t2); MUL(phidot, t, wr);

    /* wa_d = -qd1*wa*wa ; wc_d = -qd3*wc*wc */
    NEWP(wa_d); NEWP(t); NEG(t, qd1); NEWP(t2); MUL(t2, t, wa); MUL(wa_d, t2, wa);
    NEWP(wc_d); NEWP(t); NEG(t, qd3); NEWP(t2); MUL(t2, t, wc); MUL(wc_d, t2, wc);

    /* I33_d = 2*mu12*a*qd1 + 2*mu3*(b*qd2 + c*qd3) */
    NEWP(I33_d); NEWP(t); { arb_t s2; arb_init(s2); arb_mul_ui(s2, fr->mu12, 2, g_prec);
        SM(t, a, s2); arb_clear(s2); } NEWP(t2); MUL(t2, t, qd1);
    NEWP(t); MUL(t, b, qd2); NEWP(t3); MUL(t3, c, qd3); NEWP(t4); ADD(t4, t, t3);
    NEWP(t); { arb_t s2; arb_init(s2); arb_mul_ui(s2, fr->mu3, 2, g_prec);
        SM(t, t4, s2); arb_clear(s2); } ADD(I33_d, t2, t);

    /* wI_d = -I33_d * wI * wI */
    NEWP(wI_d); NEWP(t); NEG(t, I33_d); NEWP(t2); MUL(t2, t, wI); MUL(wI_d, t2, wI);

    /* s13_d = 2*(c13*a - b)*(c13*qd1 - qd2) + 2*c*qd3 */
    NEWP(s13_d); NEWP(t); SM(t, a, fr->c13); NEWP(t2); SUB(t2, t, b);
    NEWP(t); SM(t, qd1, fr->c13); NEWP(t3); SUB(t3, t, qd2);
    NEWP(t); SMSI(t, t2, 2); NEWP(t2); MUL(t2, t, t3);
    NEWP(t); MUL(t, c, qd3); NEWP(t3); SMSI(t3, t, 2); ADD(s13_d, t2, t3);
    /* s23_d = 2*(c23*a + b)*(c23*qd1 + qd2) + 2*c*qd3 */
    NEWP(s23_d); NEWP(t); SM(t, a, fr->c23); NEWP(t2); ADD(t2, t, b);
    NEWP(t); SM(t, qd1, fr->c23); NEWP(t3); ADD(t3, t, qd2);
    NEWP(t); SMSI(t, t2, 2); NEWP(t2); MUL(t2, t, t3);
    NEWP(t); MUL(t, c, qd3); NEWP(t3); SMSI(t3, t, 2); ADD(s23_d, t2, t3);

    /* g13_d = -s13_d*g13_3/2 ; g23_d = -s23_d*g23_3/2 */
    NEWP(g13_d); NEWP(t); NEG(t, s13_d); NEWP(t2); MUL(t2, t, g13_3); DSZ(g13_d, t2, 2);
    NEWP(g23_d); NEWP(t); NEG(t, s23_d); NEWP(t2); MUL(t2, t, g23_3); DSZ(g23_d, t2, 2);

    /* r_d = -z*zdot*wr ; wr_d = z*zdot*wr*wr*wr */
    NEWP(r_d); NEWP(t); NEG(t, z); NEWP(t2); MUL(t2, t, zdot); MUL(r_d, t2, wr);
    NEWP(wr_d); NEWP(t); MUL(t, z, zdot); NEWP(t2); MUL(t2, t, wr); NEWP(t3); MUL(t3, t2, wr);
    MUL(wr_d, t3, wr);

    /* sn_d = cs*phidot ; cs_d = -sn*phidot */
    NEWP(sn_d); MUL(sn_d, cs, phidot);
    NEWP(cs_d); NEWP(t); NEG(t, sn); MUL(cs_d, t, phidot);

    S_SET(out + 0, qd1); S_SET(out + 1, qd2); S_SET(out + 2, qd3);
    S_SET(out + 3, pd1); S_SET(out + 4, pd2); S_SET(out + 5, pd3);
    S_SET(out + 6, zdot); S_SET(out + 7, phidot);
    S_SET(out + 8, wa_d); S_SET(out + 9, wc_d); S_SET(out + 10, wI_d);
    S_SET(out + 11, g13_d); S_SET(out + 12, g23_d);
    S_SET(out + 13, r_d); S_SET(out + 14, wr_d);
    S_SET(out + 15, sn_d); S_SET(out + 16, cs_d);
}
#undef NEWP
#undef ADD
#undef SUB
#undef MUL
#undef NEG
#undef SM
#undef SD
#undef SMSI
#undef ADDSC
#undef SUBSC
#undef DSZ
#undef COEF_DIV_SI
