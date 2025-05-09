
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>


#include "matrix.h"
#include "rng.h"
#include "param.h"
#include "util.h"
int disjoint_test(gf * u, gf * v );
int Test_disjoint(gf * L,int n);
gf* Random_Vect(int m);
gf_t radom_element();
gf_t radom_nonzero_element();
void generate_random_vector(int m, gf *vect);
void init_random_element(gf *U);
mat_t power_srivastava_matrix(mat_t H,int power);
gf* Init_Random_U();
void cauchy_support_centro(gf_t *z, gf_t *L,gf_t *w);
int key_pair_centro(binmat_t Hs,binmat_t *R,mat_t H,gf_t *alpha,gf_t *z,gf_t *w,int s);
int key_pair(unsigned char * pk, unsigned char * sk);
void set_y_from_uvz(gf_t * u, gf_t* v, gf_t * Z, gf_t* y);
int Try(binmat_t A);
void sha3_keccak();
mat_t build_parit_check_srivastava_code(gf_t *z, gf_t *alpha,gf_t *w,int s);
void generate_constrained_elements(
	int q, int r,int n, gf_t alpha, gf_t *z, gf_t *L,gf_t *omega);
gf_t random_mod_q(int q);