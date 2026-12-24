#include "nmod_mat_poly.h"

void nmod_mat_poly_print(const nmod_mat_poly_t matp)
{
    nmod_mat_t cmat;
	for (slong i = 0; i < matp->length; i++)
    {
        nmod_mat_poly_coeff_attach(cmat, matp, i);
		nmod_mat_print(cmat);
    }
}

void nmod_mat_poly_print_pretty(const nmod_mat_poly_t matp)
{
    flint_printf("r: %wd, c: %wd, len: %wd, mod: %wu\n",
           matp->r, matp->c, matp->length, matp->mod.n);
    nmod_mat_t cmat;
	for (slong i = 0; i < matp->length; i++)
    {
        flint_printf("coeff %wd:\n", i);
        nmod_mat_poly_coeff_attach(cmat, matp, i);
        nmod_mat_print_pretty(cmat);
    }
}
