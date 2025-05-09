
#ifndef POLY_H
#define POLY_H

#include "gf.h"
#include "param.h"
#include <stdbool.h>
#include "matrix.h"
typedef struct polynome {
  int deg, size;
  gf_t * coeff;
} * poly_t; /* polynomial has coefficients in the finite field */

#ifndef TRUE
#define TRUE 1
#define FALSE 0
#endif

#define poly_deg(p) ((p)->deg)
#define poly_size(p) ((p)->size)
#define poly_set_deg(p, d) ((p)->deg = (d))
#define poly_coeff(p, i) ((p)->coeff[i])
#define poly_set_coeff(p, i, a) ((p)->coeff[i] = (a))
#define poly_addto_coeff(p, i, a) ((p)->coeff[i] = gf_add((p)->coeff[i], (a)))
#define poly_multo_coeff(p, i, a) ((p)->coeff[i] = gf_mul((p)->coeff[i], (a)))
#define poly_tete(p) ((p)->coeff[(p)->deg])

/****** poly.c ******/
int poly_is_null(poly_t p);
int poly_calcule_deg(poly_t p);
poly_t poly_alloc(int d);
poly_t poly_alloc_from_string(int d, const unsigned char * s);
poly_t poly_copy(poly_t p);
void poly_free(poly_t p);
void poly_set_to_zero(poly_t p);
void poly_set(poly_t p, poly_t q);
poly_t poly_mul(poly_t p, poly_t q);
poly_t poly_mul_scalar(poly_t p, gf_t a);
void poly_rem(poly_t p, poly_t g);
void poly_sqmod_init(poly_t g, poly_t * sq);
void poly_sqmod(poly_t res, poly_t p, poly_t * sq, int d);
poly_t poly_gcd(poly_t p1, poly_t p2);
poly_t poly_quo(poly_t p, poly_t d);
gf_t poly_eval(poly_t p, gf_t a);
int poly_degppf(poly_t g);
void poly_eeaux(poly_t * u, poly_t * v, poly_t p, poly_t g, int t);
void inv_poly_mod(poly_t *res1,poly_t *res2,poly_t p, poly_t g);
poly_t poly_unit();
poly_t * poly_syndrome_init(poly_t generator, gf_t *support, int n);
poly_t * poly_sqrtmod_init(poly_t g);
poly_t poly_randgen_irred(int t, int (*u8rnd)());
void poly_add_free (poly_t r, poly_t a, poly_t b);

void Sq_mod(poly_t p, poly_t * sq, int t );
void poly_display(poly_t p, int n);
void Tr_pol(poly_t * tr,poly_t p, int e, int m) ;
int BTA_round(poly_t sigma, gf_t * res, poly_t * tr, int e, int d, int num_tr) ;
int BTA(poly_t sigma, gf_t * res) ;
poly_t  build_poly_generator(gf_t *z);
poly_t poly_sqrt(poly_t p, poly_t g);
void poly_xgcd(poly_t a, poly_t b,poly_t *r1,poly_t *r2);
poly_t poly_division(poly_t a,poly_t b);
poly_t poly_remaind(poly_t a,poly_t b);
poly_t poly_sqrt_root(poly_t p, poly_t g);
int power(int base, int degree);
poly_t sqrt_x(poly_t g);
poly_t poly_pow(poly_t base, int exponent, poly_t mod);
poly_t poly_xgcd_goppa(poly_t a, poly_t b);
poly_t poly_pgcd(poly_t a, poly_t b);
gf_t poly_evaluate(poly_t p, gf_t a);
poly_t polynome_syndrome(mat_t H, const unsigned long *mot);
poly_t poly_pow_multiple_2(poly_t p,poly_t mod,int k); //calculer p^k avec k puissance de 2
poly_t poly_normalize(poly_t p);
int root_finding(poly_t f,gf_t *roots);
gf_t gf_random();  // Fonction pour générer un élément aléatoire dans F_q
poly_t poly_srivastava(gf * W, int s, int t);
void poly_set_to_unit(poly_t p);
#endif /* POLY_H */