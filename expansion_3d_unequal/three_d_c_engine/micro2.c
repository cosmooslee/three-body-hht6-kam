#include <stdio.h>
#include "flint.h"
#include "arb.h"
#include "arb_poly.h"
int main(){
    slong prec=200;
    arb_t x; arb_init(x); arb_set_d(x, 0.25); arb_add_error_2exp_si(x, -199);
    arb_poly_t a,b,r; arb_poly_init(a); arb_poly_init(b); arb_poly_init(r);
    arb_poly_set_coeff_arb(a, 0, x); arb_poly_set_coeff_arb(b, 0, x);
    printf("rad x = "); mag_printd(arb_radref(x), 5); printf("\n");
    arb_poly_sub_series(r, a, b, 4, prec);
    printf("len %ld, rad r[0] = ", arb_poly_length(r)); mag_printd(arb_radref(r->coeffs), 5); printf("\n");
    arb_poly_sub(r, a, b, prec);
    printf("plain sub rad = "); mag_printd(arb_radref(r->coeffs), 5); printf("\n");
    arb_poly_scalar_mul(a, a, x, prec);
    printf("scalar mul inplace rad = "); mag_printd(arb_radref(a->coeffs), 5); printf("\n");
    return 0;
}
