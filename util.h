
#include<stdlib.h>
#include<stdio.h>
#include<sys/types.h>
#include<stdint.h>
#include"matrix.h"
#include"time.h"
#include "keccak.h"
#include <stdbool.h>
void add_t_bits_to_c(unsigned char *c, int t);
unsigned char* extend(unsigned char* m, int size1 , int size2);
unsigned char* inv_extend(unsigned char* m, int size1, int size2);
int weight(unsigned char *r, int size);

unsigned char *random_m(int size);

int indice_in_vec(unsigned int * v, int j, int size);

unsigned char* random_e(int size, int q, int w,  unsigned char* sigma);

int  compare(unsigned char* tab1,unsigned char* tab2, int size);

unsigned char* gf_to_char(gf* a, int lenght);

gf sum_vect_element(gf* w,int length);
void set_vy_from_sk(gf* v, gf * y, const unsigned char * sk);
void set_sk_from_vy(gf * v, gf * y,unsigned char * sk);
void set_y_from_uvz(gf * u, gf* v, gf * Z, gf* y);
void set_vy_from_sk(gf* v, gf * y, const unsigned char * sk);
int bin_weight(unsigned char *r, int size);
int factorial(int n);
int compute_c_n_t(int n,int t);
void generate_random_sequence(unsigned char* r,int l);
void print_sequence(unsigned char* r,int l);
char* generate_one_binary_word(int n, int w);
int inverse_binomial(int x,int j);
int binomial_coefficient(int n, int k);
void fixed_weight(char* e, int x);
void gen_prn(const unsigned char* in,int inLen,unsigned char* out,int outLen);
void hash_sh3_keccak(const unsigned long* in, int inLongLen, unsigned long* out, int outLongLen);
void kdf_secret(unsigned char *K,const unsigned char *e);
void char_to_bit(const unsigned char *mot, int *m,int l);
void bit_to_char(const int *m, unsigned char *mot, int l);
int* base_expression(int value, int m);
void vector_matrix_mul(const unsigned char *m, const binmat_t G, unsigned char *result);
unsigned char *m_to_char(const int *m);
unsigned long *gen_error_vector(int n, int t);
void copy_bits_exact(unsigned long *dest, int dest_offset,
                     const unsigned long *src, int src_offset,
                     int bit_count);
uint32_t rand_mod(uint32_t max);
bool compare_ulong_ptrs_nullable(const unsigned long *m, const unsigned long *c);
void print_sequence_long(const unsigned long* r, int l);