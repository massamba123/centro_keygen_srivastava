/******************************************************************************************
 * BINARY DAGS: Key Encapsulation using binary dyadic GS Codes.                            *
 * This is the binary version of DAGS  submitted to the NIST Post=Quantum Cryptography.    *
 * For any other usage , contact the author(s) to ascode_dimmension permission.            *
 *******************************************************************************************
 */

#include "gf.h"
#include "param.h"
#ifndef _MATRIX_H
#define _MATRIX_H

typedef struct matrix {
	int rown; //number of rows.
	int coln; //number of columns.
	int rwdcnt; //number of words in a row
	int alloc_size; //number of allocated bytes
	unsigned long **elem; //row index.
} binmat_t;

typedef struct Matrix {
	unsigned int rown;
	unsigned int coln;
	int rwdcnt; //number of words in a row
	gf_t **coeff;
} mat_t;

typedef struct _centro_Matrix {
	//unsigned int ordre;
	int rwdcnt; //number of words in a row
	int alloc_size; //number of allocated bytes
	unsigned long *coeff;
} C_mat;

typedef struct quasi_centro_Matrix {
	unsigned int rown;
	unsigned int coln;
	unsigned int ordre;
	C_mat **dblock;
} QC_mat;

#define mat_coeff(A, i, j) (((A).elem[(i)][(j) / BITS_PER_LONG] >> (j % BITS_PER_LONG)) & 1)
//#define mat_row(A, i) ((A)->elem + ((i) * A->rwdcnt))
#define mat_set_coeff_to_one(A, i, j) ((A).elem[(i)][(j) / BITS_PER_LONG] |= (1UL << ((j) % BITS_PER_LONG)))
#define mat_change_coeff(A, i, j) ((A).elem[(i)][ (j) / BITS_PER_LONG] ^= (1UL << ((j) % BITS_PER_LONG)))
#define swaprows(A, i, k) {unsigned long * pt = A.elem[i]; A.elem[i] =A.elem[k]; A.elem[k] = pt;}
//#define mat_set_to_zero(R) memset((R)->elem,0,(R)->alloc_size);
//#define mat_set_to_zero(R) memset((R)->elem,0,(R)->alloc_size);

//For Centro Blocks
#define C_mat_coeff(A, j) (((A).coeff[(j) / BITS_PER_LONG] >> (j % BITS_PER_LONG)) & 1)
#define C_mat_set_coeff_to_one(A, j) ((A).coeff[(j) / BITS_PER_LONG] |= (1UL << ((j) % BITS_PER_LONG)))
#define C_mat_change_coeff(A, j) ((A).coeff[ (j) / BITS_PER_LONG] ^= (1UL << ((j) % BITS_PER_LONG)))
// Quasi_Centro Operation
#define QC_swaprows(A, i, k) {C_mat * pt = A.dblock[i]; A.dblock[i] =A.dblock[k]; A.dblock[k] = pt;}
void produit_vector_matrix_Fq(unsigned long *Res, unsigned char *u, mat_t A);
mat_t mat_F_q_ini(int rown, int coln);
binmat_t mat_ini(int rown, int coln);
C_mat C_mat_ini(int size);
QC_mat QC_mat_ini(int rown, int coln, int ordre);
QC_mat QC_mat_ini_Id(int rown, int coln, int ordre);
C_mat C_mat_ini_Id(int ordre);
void C_mat_aff(C_mat A, int ordre);
void QC_mat_aff(QC_mat A);
C_mat C_standarC_multiplication_binary(int ordre, C_mat a, C_mat b);
C_mat C_karatsuba_binary(int ordre, C_mat a, C_mat b);
C_mat C_multiplication_binary(int ordre, C_mat a, C_mat b);
int C_binary_det(C_mat a, int ordre);
C_mat C_binary_sum(int ordre, C_mat a, C_mat b);
//int binary_quasidyadic_pivot(QC_mat a,int j, unsigned int* p);
int is_null_dyadic(C_mat a);
//QC_mat QC_LU_inverse(QC_mat M);
QC_mat multiply_quasi_dyadic_matrices(QC_mat A, QC_mat B);
//QC_mat QC_copy_sub_square(QC_mat M);
//int binary_quasidyadic_Square_LU(QC_mat M, unsigned int* permutation);
int C_GaussElim(QC_mat H);
binmat_t C_full_binary_from_dyadic(QC_mat QD);
void QC_secret_matrix(mat_t H, gf_t *z, gf_t *L);
void QC_mat_pub(QC_mat R, QC_mat H);
//binmat_t mat_ini_from_string(int rown, int coln, const unsigned char * s);
void mat_free(binmat_t A);
void C_mat_free(C_mat A);
void QC_mat_free(QC_mat A);
//binmat_t mat_copy(binmat_t A);
void mat_rowxor(binmat_t A, int a, int b);
int* mat_rref(binmat_t A);
//void mat_vec_mul(unsigned long *cR, unsigned char *x, binmat_t A);
//binmat_t mat_mul(binmat_t A, binmat_t B);
void mat_aff(binmat_t A);
mat_t matrix_init(int rown, int coln);
void aff_mat(mat_t mat);
void print_vect(gf_t *v, int len, char* text);
void secret_CENTRO_bin_matrix(binmat_t H, gf_t *u, gf_t *v);
void secret_sym_bin_matrix(binmat_t H, gf_t *u, gf_t *v, gf_t *z);
void mat_free_nb(mat_t A);
void aff_bin_mat(binmat_t mat);
binmat_t mat_from_pk(const unsigned char* pk);
void mat_t_aff_srivastava_latex(mat_t mat,char *text);
void produit_vector_matrix(unsigned long *Res, const unsigned long *m, const binmat_t A);
void G_mat_pub(binmat_t G, binmat_t H_syst);
void secret_matrix_new1(binmat_t H_bin, gf_t *u, gf_t *v, gf_t *z);
int gausselim(binmat_t M);
void mat_t_aff_latex(mat_t mat,char *text);
void aff_bin_mat_latex(binmat_t mat,char *text);
void transform_parity_matrix_centrosymetric_form(binmat_t H,binmat_t H_cs);
void original_parity_matrix_centrosymetric_form(binmat_t H,binmat_t H_cs);
int *get_first_row_as_char(binmat_t A);
void secret_sym_bin_matrix_srivastava(binmat_t Hbin, mat_t H);
int matrix_inverse(mat_t A, mat_t S) ;
mat_t matrix_init_identity(int rown);
mat_t matrix_multiplication(mat_t A, mat_t B);
mat_t matrix_copy(mat_t A);
int matrix_inverse_gauss_jordan(mat_t *A, mat_t *inverse);
int inverse_matrix_mat(mat_t *A, mat_t *inverse);
void secret_dyadic_bin_matrix(binmat_t H, gf_t *u, gf_t *v, gf_t *z);
#endif

