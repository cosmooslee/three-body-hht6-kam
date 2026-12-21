#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <time.h>
#include "flint.h"
#include "arb.h"
#include "arb_poly.h"
#include "acb_poly.h"

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

int main(){
    slong prec=200, n=40, i, it, NIT=2000;
    arb_poly_t a,b,c; arb_poly_init(a); arb_poly_init(b); arb_poly_init(c);
    { arb_t tmp, tmp2; arb_init(tmp); arb_init(tmp2);
    for(i=0;i<n;i++){
        arb_set_d(tmp, 0.1*i+0.01);
        arb_add_error_2exp_si(tmp, -170);
        arb_poly_set_coeff_arb(a,i,tmp);
        arb_set_d(tmp2, 0.07*i+0.02);
        arb_poly_set_coeff_arb(b,i,tmp2);
    }
    arb_clear(tmp); arb_clear(tmp2); }
    double t0=now();
    for(it=0; it<NIT; it++) arb_poly_mullow(c, a, b, n, prec);
    double t1=now();
    printf("arb_poly_mullow len40: %.2f us\n", (t1-t0)/NIT*1e6);
    t0=now();
    for(it=0; it<NIT*10; it++) arb_poly_add(c, a, b, prec);
    t1=now();
    printf("arb_poly_add len40: %.2f us\n", (t1-t0)/(NIT*10)*1e6);
    t0=now();
    for(it=0; it<NIT*10; it++) arb_poly_scalar_mul(c, a, arb_poly_get_coeff_ptr(b,0), prec);
    t1=now();
    printf("arb_poly_scalar_mul len40: %.2f us\n", (t1-t0)/(NIT*10)*1e6);
    arb_t x,y,z; arb_init(x); arb_init(y); arb_init(z);
    arb_set_d(x, 0.123); arb_set_d(y, 0.456); arb_add_error_2exp_si(x,-150);
    t0=now();
    for(it=0; it<NIT*1000; it++){ arb_mul(z,x,y,prec); }
    t1=now();
    printf("arb_mul: %.1f ns\n", (t1-t0)/(NIT*1000)*1e9);
    t0=now();
    for(it=0; it<NIT*1000; it++){ arb_add(z,x,y,prec); }
    t1=now();
    printf("arb_add: %.1f ns\n", (t1-t0)/(NIT*1000)*1e9);
    t0=now();
    for(it=0; it<NIT*10; it++){ arb_poly_inv_series(c, a, n, prec); }
    t1=now();
    printf("arb_poly_inv_series len40: %.2f us\n", (t1-t0)/(NIT*10)*1e6);
    t0=now();
    for(it=0; it<NIT*10; it++){ arb_poly_sin_series(c, a, n, prec); }
    t1=now();
    printf("arb_poly_sin_series len40: %.2f us\n", (t1-t0)/(NIT*10)*1e6);
    t0=now();
    for(it=0; it<NIT*10; it++){ arb_poly_rsqrt_series(c, a, n, prec); }
    t1=now();
    printf("arb_poly_rsqrt_series len40: %.2f us\n", (t1-t0)/(NIT*10)*1e6);
    t0=now();
    for(it=0; it<NIT*10; it++){ arb_poly_sqrt_series(c, a, n, prec); }
    t1=now();
    printf("arb_poly_sqrt_series len40: %.2f us\n", (t1-t0)/(NIT*10)*1e6);
    return 0;
}
