#include <stdio.h>
#include <time.h>
#include "flint.h"
#include "arb.h"
#include "arb_poly.h"
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
int main(){
    slong prec=200, n=40, i, it, NIT=500;
    flint_rand_t st; flint_rand_init(st); flint_rand_set_seed(st, 7, 11);
    arb_poly_t a,b,c; arb_poly_init(a); arb_poly_init(b); arb_poly_init(c);
    arb_t t; arb_init(t);
    for(i=0;i<n;i++){
        arb_randtest(t, st, 200, 10); arb_poly_set_coeff_arb(a,i,t);
        arb_randtest(t, st, 200, 10); arb_poly_set_coeff_arb(b,i,t);
    }
    double t0=now();
    for(it=0; it<NIT; it++) arb_poly_mullow(c, a, b, n, prec);
    double t1=now();
    printf("arb_poly_mullow len40 (200-bit balls): %.2f us\n", (t1-t0)/NIT*1e6);
    t0=now();
    for(it=0; it<NIT*10; it++) arb_poly_add_series(c, a, b, n, prec);
    t1=now();
    printf("add_series len40: %.2f us\n", (t1-t0)/(NIT*10)*1e6);
    t0=now();
    for(it=0; it<NIT*10; it++) arb_poly_scalar_mul(c, a, t, prec);
    t1=now();
    printf("scalar_mul len40: %.2f us\n", (t1-t0)/(NIT*10)*1e6);
    return 0;
}
