#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <time.h>
#include <math.h>
#include "util.h"
#include "matrix.h"
#include "poly.h"
//#include "fichier.h"
#include "param.h"

/**
 * @brief  function compute the syndrome S in polynomial form with inputs a short IV and a Parity matrix H
 * @param H - parity check matrix
 * @param mot - short IV
 * @param S the polynomial syndrome.
 */
// void polynome_syndrome(binmat_t H, const unsigned char *mot, poly_t S);
int decode_error(unsigned long *m, long *code_word, mat_t Hs, gf_t *z, gf_t *alpha, gf_t *w);
poly_t compute_syndrome_goppa(const unsigned char *c, gf_t *L, poly_t g);
poly_t cons_syndrome_polynomial(int n, int tt, const char *u, const mat_t H);
void encode_message(int k, int n, int m, int t, binmat_t Gbin, int *cw) ;
void precompute_inverse(gf_t *z,gf_t *L,poly_t g,poly_t **invs);
mat_t get_invetible_matrix_grom_params(gf_t *w);