#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <inttypes.h>
#include "key_gen.h"
#include "util.h"
#include "encapsulation.h"
#include "poly.h"
#include "decoding.h"
#include "matrix.h"
int main()
{
    binmat_t Hs, G, Hcs, H_original;
    poly_t gamma, lamda, re, uu, u, quotient, resto, app, temp;
    poly_t gen;
    int t = order;
    int s = pol_deg;
    int st =order * pol_deg;
    unsigned long *m;
    int n = code_length;
	int r = mst;
    unsigned long *sigma = calloc(BITS_TO_LONG(code_length), sizeof(unsigned long));
    unsigned long *e = calloc(BITS_TO_LONG(code_length), sizeof(unsigned long));
    unsigned long *c1 = calloc(BITS_TO_LONG(n), sizeof(unsigned long));
    unsigned long *c = calloc(BITS_TO_LONG(n), sizeof(unsigned long));
    unsigned long *c2 = calloc(BITS_TO_LONG(n-r), sizeof(unsigned long));
    unsigned long *error = calloc(BITS_TO_LONG(n-r), sizeof(unsigned long));
    unsigned long *test = calloc(BITS_TO_LONG(n-r), sizeof(unsigned long));
    gf_t *alpha,*w, *z;
    z = (gf_t *)calloc(code_length, sizeof(gf_t));
    alpha = (gf_t *)calloc(code_length, sizeof(gf_t));
    w = (gf_t *)calloc(order, sizeof(gf_t));
    int i, j;
    Hcs = mat_ini((order)*CENTRO_EXT_DEGREE, code_length);
    Hs = mat_ini((order)*s*EXT_DEGREE, code_length);
    H_original = mat_ini((order)*EXT_DEGREE, code_length);
    mat_t H = mat_F_q_ini(st, code_length);
    m = random_m(n-r);
    key_pair_centro(Hs, &G, H, alpha, z,w,s);
    mat_t C = get_invetible_matrix_grom_params(w);
    // build_parit_check_srivastava_code(z, alpha,w,s);
    H = build_parit_check_srivastava_code(z, alpha,w,s);
    mat_t H_alternant = matrix_multiplication(C,H);
    // // aff_bin_mat(G);
    produit_vector_matrix(c, m, G);
    print_sequence_long(c, n);
    e = gen_error_vector(code_length, st/2);
    xor_long(c1, c, e, code_length);
    print_sequence_long(c1, n);
    decode_error(error, c1, H_alternant, z, alpha, w);
    print_sequence_long(error, n);
    if (compare_ulong_ptrs_nullable(c1, error) == 0)
    {
        printf("Decapsulation failed\n");
    }
    else
    {
        printf("Decapsulation succeeded\n");
    }

}