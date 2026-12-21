#include <stdio.h>
#include <time.h>
#include "flint.h"
#include "arb.h"
#include "acb.h"
#include "arb_poly.h"
#include "acb_poly.h"
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
int main(){
    slong prec=200, n=44, i, it, NIT=2000;
    arb_poly_t a,b,c; arb_poly_init(a); arb_poly_init(b); arb_poly_init(c);
    acb_poly_t A,B,C; acb_poly_init(A); acb_poly_init(B); acb_poly_init(C);
    arb_t t; arb_init(t);
    for(i=0;i<n;i++){
        arb_set_d(t, 0.1*i+0.01); arb_add_error_2exp_si(t,-15); arb_poly_set_coeff_arb(a,i,t);
        arb_set_d(t, 0.07*i+0.02); arb_add_error_2exp_si(t,-15); arb_poly_set_coeff_arb(b,i,t);
    }
    for(i=0;i<n;i++){
        acb_t z; acb_init(z);
        arb_set_d(t, 0.1*i+0.01); arb_add_error_2exp_si(t,-15);
        acb_set_arb(z, t); acb_poly_set_coeff_acb(A,i,z);
        arb_set_d(t, 0.07*i+0.02); arb_add_error_2exp_si(t,-15);
        acb_set_arb(z, t); acb_poly_set_coeff_acb(B,i,z);
        acb_clear(z);
    }
    double t0=now();
    for(it=0; it<NIT; it++) arb_poly_mullow(c, a, b, n, prec);
    double t1=now();
    printf("arb_poly_mullow len44: %.2f us\n", (t1-t0)/NIT*1e6);
    t0=now();
    for(it=0; it<NIT; it++) acb_poly_mullow(C, A, B, n, prec);
    t1=now();
    printf("acb_poly_mullow len44: %.2f us\n", (t1-t0)/NIT*1e6);
    t0=now();
    for(it=0; it<NIT*10; it++) arb_poly_add_series(c, a, b, n, prec);
    t1=now();
    printf("arb_poly_add_series len44: %.2f us\n", (t1-t0)/(NIT*10)*1e6);
    t0=now();
    for(it=0; it<NIT*10; it++) acb_poly_add_series(C, A, B, n, prec);
    t1=now();
    printf("acb_poly_add_series len44: %.2f us\n", (t1-t0)/(NIT*10)*1e6);
    t0=now();
    for(it=0; it<NIT*10; it++) arb_poly_scalar_mul(c, a, t, prec);
    t1=now();
    printf("arb_poly_scalar_mul len44: %.2f us\n", (t1-t0)/(NIT*10)*1e6);
    {
        acb_t z; acb_init(z); acb_set_arb(z, t);
        t0=now();
        for(it=0; it<NIT*10; it++) acb_poly_scalar_mul(C, A, z, prec);
        t1=now();
        printf("acb_poly_scalar_mul len44: %.2f us\n", (t1-t0)/(NIT*10)*1e6);
        acb_clear(z);
    }
    return 0;
}
