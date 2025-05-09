
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "math.h"
#include "gf.h"
#include "poly.h"
#include "util.h"

/*********************************************************************************************/
////////////////////////////////////POLYNOMIAL Functions///////////////////////////////////////
/*********************************************************************************************/

poly_t poly_alloc(int d) {
  poly_t p;

  p = (poly_t) malloc(sizeof (struct polynome));
  p->deg = -1;
  p->size = d + 1;
  p->coeff = (gf_t *) calloc(p->size, sizeof (gf_t));
  return p;
}

// assumes s has the proper allocated size
poly_t poly_alloc_from_string(int d, const unsigned char * s) {
  poly_t p;

  p = (poly_t) malloc(sizeof (struct polynome));
  p->deg = -1;
  p->size = d + 1;
  p->coeff = (gf_t *) s;
  return p;
}

poly_t poly_copy(poly_t p) {
  poly_t q;
  q = (poly_t) malloc(sizeof (struct polynome));
  q->deg = p->deg;
  q->size = p->size;
  q->coeff = (gf_t *) calloc(q->size, sizeof (gf_t));
  memcpy(q->coeff, p->coeff, p->size * sizeof (gf_t));
  return q;
}

void poly_free(poly_t p) {
  free(p->coeff);
  free(p);
}

void poly_set_to_zero(poly_t p) {
  memset(p->coeff, 0, p->size * sizeof (gf_t));
  p->deg = -1;
}

int poly_calcule_deg(poly_t p) {
  int d = p->size - 1;
  while ((d >= 0) && (p->coeff[d] == gf_zero()))
    --d;
  p->deg = d;
  return d;
}
// copy q in p
void poly_set(poly_t p, poly_t q) {
  int d = p->size - q->size;
  if (d < 0) {
    memcpy(p->coeff, q->coeff, p->size * sizeof (gf_t));
    poly_calcule_deg(p);
  }
  else {
    memcpy(p->coeff, q->coeff, q->size * sizeof (gf_t));
    memset(p->coeff + q->size, 0, d * sizeof (gf_t));
    p->deg = q->deg;
  }
}

gf_t poly_eval_aux(gf_t * coeff, gf_t a, int d) {
  gf_t b;

  b = coeff[d--];
  for (; d >= 0; --d)
    if (b != gf_zero())
      b = gf_add(gf_mul(b, a), coeff[d]);
    else
      b = coeff[d];
  return b;
}
gf_t poly_evaluate(poly_t p, gf_t a) {
    // Initialiser le résultat à 0 (élément neutre de l'addition dans F_{2^m})
    gf_t result = gf_zero();

    // Parcourir les coefficients du polynôme de degré élevé à faible
    for (int i = p->deg; i >= 0; i--) {
        // result = result * a + p->coeff[i]
        result = gf_add(gf_mul(result, a), p->coeff[i]);
    }

    return result; // Retourner la valeur évaluée
}
poly_t poly_mul(poly_t p, poly_t q) {
  int i,j,dp,dq;
  poly_t r;

  poly_calcule_deg(p);
  poly_calcule_deg(q);
  dp = poly_deg(p);
  dq = poly_deg(q);
  r=poly_alloc(dp+dq);
  for (i = 0; i <= dp; ++i)
    for (j = 0; j <= dq; ++j)
      poly_addto_coeff(r,i+j,gf_mul(poly_coeff(p,i),poly_coeff(q,j)));
  poly_calcule_deg(r);

  return(r);
}
poly_t poly_mul_scalar(poly_t p, gf_t a) {
  int i,j,dp,dq;
  poly_t r;

  poly_calcule_deg(p);
  dp = poly_deg(p);
  r=poly_alloc(dp);
  for (i = 0; i <= dp; ++i)
      poly_addto_coeff(r,i,gf_mul(poly_coeff(p,i),a));
  poly_calcule_deg(r);

  return(r);
}
gf_t poly_eval(poly_t p, gf_t a) {
  return poly_eval_aux(p->coeff, a, poly_deg(p));
}

// p contain it's remainder modulo g
void poly_rem(poly_t p, poly_t g) {
  int i, j, d;
  gf_t a, b;

  d = poly_deg(p) - poly_deg(g);
  if (d >= 0) {
    a = gf_inv(poly_tete(g));
    for (i = poly_deg(p); d >= 0; --i, --d) {
      if (poly_coeff(p, i) != gf_zero()) {
	b = gf_mul_fast(a, poly_coeff(p, i));
	for (j = 0; j < poly_deg(g); ++j)
	  poly_addto_coeff(p, j + d, gf_mul_fast(b, poly_coeff(g, j)));
	poly_set_coeff(p, i, gf_zero());
      }
    }
    poly_set_deg(p, poly_deg(g) - 1);
    while ((poly_deg(p) >= 0) && (poly_coeff(p, poly_deg(p)) == gf_zero()))
      poly_set_deg(p, poly_deg(p) - 1);
  }
}

void poly_sqmod_init(poly_t g, poly_t * sq) {
  int i, d;

  d = poly_deg(g);

  for (i = 0; i < d / 2; ++i) {
    // sq[i] = x^(2i) mod g = x^(2i)
    poly_set_to_zero(sq[i]);
    poly_set_deg(sq[i], 2 * i);
    poly_set_coeff(sq[i], 2 * i, gf_unit());
  }

  for (; i < d; ++i) {
    // sq[i] = x^(2i) mod g = (x^2 * sq[i-1]) mod g
    memset(sq[i]->coeff, 0, 2 * sizeof (gf_t));
    memcpy(sq[i]->coeff + 2, sq[i - 1]->coeff, d * sizeof (gf_t));
    poly_set_deg(sq[i], poly_deg(sq[i - 1]) + 2);
    poly_rem(sq[i], g);
  }
}

/*Modulo p square of a certain polynomial g, sq[] contains the square
Modulo g of the base canonical polynomials of degree < d, where d is
the degree of G. The table sq[] will be calculated by poly_sqmod_init*/

void poly_sqmod(poly_t res, poly_t p, poly_t * sq, int d) {
  int i, j;
  gf_t a;

  poly_set_to_zero(res);

  // terms of low degree
  for (i = 0; i < d / 2; ++i)
    poly_set_coeff(res, i * 2, gf_square(poly_coeff(p, i)));

  // terms of high degree
  for (; i < d; ++i) {
    if (poly_coeff(p, i) != gf_zero()) {
      a = gf_square(poly_coeff(p, i));
      for (j = 0; j < d; ++j)
	poly_addto_coeff(res, j, gf_mul_fast(a, poly_coeff(sq[i], j)));
    }
  }

  // Update degre
  poly_set_deg(res, d - 1);
  while ((poly_deg(res) >= 0) && (poly_coeff(res, poly_deg(res)) == gf_zero()))
    poly_set_deg(res, poly_deg(res) - 1);
}

// destructive
poly_t poly_gcd_aux(poly_t p1, poly_t p2) {
  if (poly_deg(p2) == -1)
    return p1;
  else {
    poly_rem(p1, p2);
    return poly_gcd_aux(p2, p1);
  }
}

poly_t poly_gcd(poly_t p1, poly_t p2) {
  poly_t a, b, c;

  a = poly_copy(p1);
  b = poly_copy(p2);
  if (poly_deg(a) < poly_deg(b))
    c = poly_copy(poly_gcd_aux(b, a));
  else
    c = poly_copy(poly_gcd_aux(a, b));
  poly_free(a);
  poly_free(b);
  return c;
}

poly_t poly_quo(poly_t p, poly_t d) {
  int i, j, dd, dp;
  gf_t a, b;
  poly_t quo, rem;

  dd = poly_calcule_deg(d);
  dp = poly_calcule_deg(p);
  rem = poly_copy(p);
  quo = poly_alloc(dp - dd);
  poly_set_deg(quo, dp - dd);
  a = gf_inv(poly_coeff(d, dd));
  for (i = dp; i >= dd; --i) {
    b = gf_mul_fast(a, poly_coeff(rem, i));
    poly_set_coeff(quo, i - dd, b);
    if (b != gf_zero()) {
      poly_set_coeff(rem, i, gf_zero());
      for (j = i - 1; j >= i - dd; --j)
	poly_addto_coeff(rem, j, gf_mul_fast(b, poly_coeff(d, dd - i + j)));
    }
  }
  poly_free(rem);

  return quo;
}

// Returns the degree of the smallest factor
int poly_degppf(poly_t g) {
  int i, d, res;
  poly_t *u, p, r, s;

  d = poly_deg(g);
  u = malloc(d * sizeof (poly_t *));
  for (i = 0; i < d; ++i)
    u[i] = poly_alloc(d + 1);
  poly_sqmod_init(g, u);

  p = poly_alloc(d - 1);
  poly_set_deg(p, 1);
  poly_set_coeff(p, 1, gf_unit());
  r = poly_alloc(d - 1);
  res = d;
  for (i = 1; i <= (d / 2) * gf_extd(); ++i) {
    poly_sqmod(r, p, u, d);
    // r = x^(2^i) mod g
    if ((i % gf_extd()) == 0) { // so 2^i = (2^m)^j (m ext. degree)
      poly_addto_coeff(r, 1, gf_unit());
      poly_calcule_deg(r); // The degree may change
      s = poly_gcd(g, r);
      if (poly_deg(s) > 0) {
	poly_free(s);
	res = i / gf_extd();
	break;
      }
      poly_free(s);
      poly_addto_coeff(r, 1, gf_unit());
      poly_calcule_deg(r); // The degree may change
    }
    // No need for the exchange s
    s = p;
    p = r;
    r = s;
  }

  poly_free(p);
  poly_free(r);
  for (i = 0; i < d; ++i) {
    poly_free(u[i]);
  }
  free(u);

  return res;
}

// We suppose deg(g) >= deg(p)
void poly_eeaux(poly_t * u, poly_t * v, poly_t p, poly_t g, int t) {
  int i, j, dr, du, delta;
  gf_t a;
  poly_t aux, r0, r1, u0, u1;

  // initialisation of the local variables
  // r0 <- g, r1 <- p, u0 <- 0, u1 <- 1
  dr = poly_deg(g);

  r0 = poly_alloc(dr);
  r1 = poly_alloc(dr - 1);
  u0 = poly_alloc(dr - 1);
  u1 = poly_alloc(dr - 1);
  poly_set(r0, g);
  poly_set(r1, p);
  poly_set_to_zero(u0);
  poly_set_to_zero(u1);
  poly_set_coeff(u1, 0, gf_unit());
  poly_set_deg(u1, 0);

  // invariants:
  // r1 = u1 * p + v1 * g
  // r0 = u0 * p + v0 * g
  // and deg(u1) = deg(g) - deg(r0)
  // It stops when deg (r1) <t (deg (r0)> = t)
  // And therefore deg (u1) = deg (g) - deg (r0) <deg (g) - t
  du = 0;
  dr = poly_deg(r1);
  delta = poly_deg(r0) - dr;

  while (dr >= t) {
    for (j = delta; j >= 0; --j) {
      a = gf_div(poly_coeff(r0, dr + j), poly_coeff(r1, dr));
      if (a != gf_zero()) {
	// u0(z) <- u0(z) + a * u1(z) * z^j
	for (i = 0; i <= du; ++i){
	  poly_addto_coeff(u0, i + j, gf_mul_fast(a, poly_coeff(u1, i)));
	}
	// r0(z) <- r0(z) + a * r1(z) * z^j
	for (i = 0; i <= dr; ++i)
	  poly_addto_coeff(r0, i + j, gf_mul_fast(a, poly_coeff(r1, i)));
      }
    }
    // exchange
    aux = r0; r0 = r1; r1 = aux;
    aux = u0; u0 = u1; u1 = aux;

    du = du + delta;
    delta = 1;
    while (poly_coeff(r1, dr - delta) == gf_zero())
      delta++;
    dr -= delta;
  }

  poly_set_deg(u1, du);
  poly_set_deg(r1, dr);
  //return u1 and r1;
  *u=u1;
  *v=r1;

  poly_free(r0);
  poly_free(u0);
}

// The field is already defined
// Return a polynomial of degree t irreducible in the field
poly_t poly_randgen_irred(int t, int (*u8rnd)()) {
  int i;
  poly_t g;

  g = poly_alloc(t);
  poly_set_deg(g, t);
  poly_set_coeff(g, t, gf_unit());

  i = 0;
  do
    for (i = 0; i < t; ++i)
      poly_set_coeff(g, i, gf_rand(u8rnd));
  while (poly_degppf(g) < t);

  return g;
}


// p = p * x mod g
// p of degree <= deg(g)-1
void poly_shiftmod(poly_t p, poly_t g) {
  int i, t;
  gf_t a;

  t = poly_deg(g);
  a = gf_div(p->coeff[t-1], g->coeff[t]);
  for (i = t - 1; i > 0; --i)
    p->coeff[i] = gf_add(p->coeff[i - 1], gf_mul(a, g->coeff[i]));
  p->coeff[0] = gf_mul(a, g->coeff[0]);
}

poly_t * poly_sqrtmod_init(poly_t g) {
  int i, t;
  poly_t * sqrt, aux, p, q, * sq_aux;

  t = poly_deg(g);

  sq_aux = malloc(t * sizeof (poly_t));
  for (i = 0; i < t; ++i)
    sq_aux[i] = poly_alloc(t + 1);
  poly_sqmod_init(g, sq_aux);

  q = poly_alloc(t - 1);
  p = poly_alloc(t - 1);
  poly_set_deg(p, 1);

  poly_set_coeff(p, 1, gf_unit());
  // q(z) = 0, p(z) = z
  for (i = 0; i < t * gf_extd() - 1; ++i) {
    // q(z) <- p(z)^2 mod g(z)
    poly_sqmod(q, p, sq_aux, t);
    // q(z) <-> p(z)
    aux = q; q = p; p = aux;
  }
  // p(z) = z^(2^(tm-1)) mod g(z) = sqrt(z) mod g(z)

  sqrt = malloc(t * sizeof (poly_t));
  for (i = 0; i < t; ++i)
    sqrt[i] = poly_alloc(t - 1);

  poly_set(sqrt[1], p);
  poly_calcule_deg(sqrt[1]);
  for(i = 3; i < t; i += 2) {
    poly_set(sqrt[i], sqrt[i - 2]);
    poly_shiftmod(sqrt[i], g);
    poly_calcule_deg(sqrt[i]);
  }

  for (i = 0; i < t; i += 2) {
    poly_set_to_zero(sqrt[i]);
    sqrt[i]->coeff[i / 2] = gf_unit();
    sqrt[i]->deg = i / 2;
  }

  for (i = 0; i < t; ++i)
    poly_free(sq_aux[i]);
  free(sq_aux);
  poly_free(p);
  poly_free(q);

  return sqrt;
}

poly_t * poly_syndrome_init(poly_t generator, gf_t *support, int n)
{
  int i,j,t;
  gf_t a;
  poly_t * F;

  F = malloc(n * sizeof (poly_t));
  t = poly_deg(generator);

  //g(z)=g_t+g_(t-1).z^(t-1)+......+g_1.z+g_0
  //f(z)=f_(t-1).z^(t-1)+......+f_1.z+f_0

  for(j=0;j<n;j++)
    {
      F[j] = poly_alloc(t-1);
      poly_set_coeff(F[j],t-1,gf_unit());
      for(i=t-2;i>=0;i--)
	{
	  poly_set_coeff(F[j],i,gf_add(poly_coeff(generator,i+1),
				       gf_mul(support[j],poly_coeff(F[j],i+1))));
	}
      a = gf_add(poly_coeff(generator,0),gf_mul(support[j],poly_coeff(F[j],0)));
      for(i=0;i<t;i++)
	{
	  poly_set_coeff(F[j],i, gf_div(poly_coeff(F[j],i),a));
	}
    }

  return F;
}

void
poly_add_free (poly_t r, poly_t a, poly_t b)
{
     int i;
  if (a->deg == -1){
      r->deg = b->deg;
      memmove(r->coeff, b->coeff, b->deg * sizeof(gf));
  }
  else if (b->deg == -1){
      r->deg = a->deg;
    	//memcpy(r->coeff, a->coeff, a->deg * sizeof(gf));
	memmove(r->coeff, a->coeff, a->deg * sizeof(gf));
  }
  else{
      if (a->deg == b->deg){
      	r->deg = a->deg;
      	for (i = 0; i < a->deg + 1; i++){
      		r->coeff[i] = (a->coeff[i]) ^ (b->coeff[i]);
      	}
      }
      if (a->deg > b->deg){
      	r->deg = a->deg;
      	for (i = 0; i < b->deg + 1; i++)
      		r->coeff[i] = (a->coeff[i]) ^ (b->coeff[i]);
      	//memcpy(r->coeff + (b->deg + 1),
	memmove(r->coeff + (b->deg + 1),
      			a->coeff + (b->deg + 1),
						(a->deg - b->deg) * sizeof(gf));
      }
      if (b->deg > a->deg){

      	r->deg = b->deg;
      	for (i = 0; i < a->deg + 1; i++)
      		r->coeff[i] = (a->coeff[i]) ^ (b->coeff[i]);
      	memcpy(r->coeff + (a->deg + 1),
      			b->coeff + (a->deg + 1),
						(b->deg - a->deg) * sizeof(gf));
      }
    }
 }

void poly_display(poly_t p, int n){
	int i;
	for (i = 0; i < p->deg+1; i++){
		printf("%d\t",poly_coeff(p, i));
	}
	
	
	
}

void Sq_mod(poly_t p, poly_t * sq, int t){
	int i, deg=2<< t;
	poly_t Z_i;
	Z_i = poly_alloc(deg);
	poly_set_coeff(Z_i, 1, gf_unit());
	sq[0] = Z_i ;
	for (i = 1; i < t; i++){
		Z_i= poly_mul(Z_i, Z_i);
		 //poly_rem( Z_i, p);
		sq[i] = Z_i ;
	}
	poly_free(Z_i);
	
} 

void Tr_pol(poly_t * tr,poly_t p, int e, int m){
	int i;
	/*poly_t * sq;
	sq = malloc(m * sizeof (poly_t));
	for (i = 0; i < m; ++i){
    		sq[i] = poly_alloc(2<<m);
	}*/
	gf_t a;
	a = gf_exp[e];
	//printf("a= %d\n",a);
	//Sq_mod(p, sq, m);
	poly_set_coeff(tr[e],1, a);
	a = gf_square(a);
	for (i = 0; i < m; i++){
		//printf(" %d--a= %d\t",2<< i,a);
		poly_set_coeff(tr[e], 2<< i, a);
		a = gf_square(a);

	}
	
}



void Trace_pol(poly_t * tr, int e, int m){
	int i;
	gf_t a;
	a = gf_exp[e];
	poly_set_coeff(tr[e],1, a);
	a = gf_square(a);
	for (i = 0; i < m-1; i++){
		poly_set_coeff(tr[e], 2<< i, a);
		a = gf_square(a);
	}
	poly_calcule_deg(tr[e]);
}

int BTA_round(poly_t sigma, gf_t * res, poly_t * tr, int e, int d, int num_tr){
	int i,j=0;
	poly_t gcd1,gcd2;
	
	if(d==1){
		*res = gf_div(poly_coeff(sigma, 0), poly_coeff(sigma, 1));	
		return 1;
	}
	if(d==0){
		return 0;
	}
	if (e >= num_tr) {
    		return 0;
 	 }

	Trace_pol(tr, e, num_tr);
	gcd1 = poly_gcd(tr[e], sigma);
	gcd2 = poly_quo(sigma, gcd1);
	i =poly_calcule_deg(gcd1);

	j = BTA_round(gcd1, res, tr, e + 1, i,num_tr);
  	j+= BTA_round(gcd2, res+j, tr, e + 1, d-i,num_tr);
	
	poly_free(gcd1);
  	poly_free(gcd2);
	
	return j;
}
gf_t gf_random() {
    return rand() % (1 << EXT_DEGREE); // Génère un élément aléatoire dans F_{2^m}
}

int BTA(poly_t sigma, gf_t * res){
	poly_t * tr ;
	int i;
 
	tr = malloc(EXT_DEGREE * sizeof (poly_t));

	for (i = 0; i < EXT_DEGREE; ++i){
		tr[i] = poly_alloc(2<<(EXT_DEGREE-1));
	}
	
	int d=poly_calcule_deg(sigma);

	
	int r = BTA_round(sigma , res,  tr, 0, d, EXT_DEGREE);
	
	for (i = 0; i < EXT_DEGREE; ++i){
   		 //if (tr[i] != NULL)
     		 poly_free(tr[i]);
	}
  	free(tr);

	return r;
}
void inv_poly_mod(poly_t *res1,poly_t *res2,poly_t p, poly_t g){
  // int st  = (order) * EXT_DEGREE;
  // if (p->deg > g->deg){
  //   poly_xgcd(g,p,res1,res2);
  //   // on a res1*g + res2*p = 1
  //   // poly_eeaux(res1, res2, p, g, st);
  // } else {
  //   // poly_eeaux(res2, res1, g, p, st);
  //       poly_xgcd(p,g,res2,res1);
  //       // on a res1*g + res2*p = 1
  // }
}
// Fonction de construction du polynôme générateur g(X) = (X - z1)(X - z2) ... (X - zn)
poly_t build_poly_generator(gf_t *z) {
    int i;
    
    // Initialiser g(X) = 1 (polynôme constant)
    poly_t g = poly_alloc(0);
    // Construction de g(X) par multiplication successive
    for (i = 0; i < order; i++) {
        poly_t p = poly_alloc(1); // Créer (X - z[i])
        poly_set_coeff(p, 1, gf_unit());  // X
        poly_set_coeff(p, 0, z[i]); // -z[i]
        poly_calcule_deg(p);
        if (g->deg == -1)
        {
          g = poly_copy(p);
        }
        else {
        poly_t q = poly_mul(g, p);
        g = poly_copy(q);
        }
        poly_calcule_deg(g);
        // Multiplier g(X) par (X - z[i])

        // Libérer l'ancienne mémoire de g avant de le réassigner
        ; // Maintenant, `g` est mis à jour avec le nouveau produit

        // Libération de `p` qui n'est plus utile
        poly_free(p);
    }

    poly_calcule_deg(g);
    return g;
}

poly_t poly_sqrt(poly_t p, poly_t g) {
  int i;
  poly_t q = poly_alloc(0); // Initialiser q(x) = 1
  poly_set_coeff(q, 0, 0); // q(x) = 0
  poly_calcule_deg(q);
  poly_t sqr_init = poly_sqrtmod_init(g);
  for (i = 0; i < (order-1)/2+1; i++)
  {
    poly_t r = poly_alloc(i+1);
  poly_set_coeff(r, i, gf_pow(p->coeff[2*i], pow(2, EXT_DEGREE-1)));
    poly_calcule_deg(r);
    poly_add_free(q,q,r);
  }
  for (i = 0; i < (order)/2; i++)
  {
    poly_t r = poly_alloc(i+1);
  poly_set_coeff(r, i, gf_pow(p->coeff[2*i+1], pow(2, EXT_DEGREE-1)));
    poly_calcule_deg(r);
    poly_add_free(q,q,poly_mul(r, sqr_init));
  }
  return q;
}
void poly_xgcd(poly_t a, poly_t b,poly_t *r1,poly_t *r2){  
  int i,j;
  poly_t *s,*t,*r;
  int size = order * EXT_DEGREE;
  s = malloc((size*2) * sizeof (poly_t));
  t = malloc((size*2) * sizeof (poly_t));
  r = malloc((size*2) * sizeof (poly_t));
    s[0] = poly_alloc(0);  // s[0] = 1
    poly_set_coeff(s[0], 0, gf_unit());
    poly_calcule_deg(s[0]);
    s[1] = poly_alloc(0);  // s[1] = 0
    poly_set_coeff(s[1], 0, gf_zero());
    poly_calcule_deg(s[1]);

    t[0] = poly_alloc(0);  // t[0] = 0
    poly_set_coeff(t[0], 0, gf_zero());
    poly_calcule_deg(t[0]);

    t[1] = poly_alloc(0);  // t[1] = 1
    poly_set_coeff(t[1], 0, gf_unit());
    poly_calcule_deg(t[1]);
    r[0] = poly_copy(a);
    r[1] = poly_copy(b);
  i = 2;
  while (poly_is_null(r[i-1]) == 0){
    poly_t q = poly_division(r[i-2],r[i-1]);
    r[i] = poly_alloc(r[i-2]->size + r[i-1]->size + q->size);
    poly_t ri = poly_mul(q,r[i-1]);
    poly_calcule_deg(ri);
    poly_add_free(r[i], r[i-2],ri);
    poly_calcule_deg(r[i]);
    s[i] = poly_alloc(s[i-2]->size + s[i-1]->size + q->size );
    t[i] = poly_alloc(t[i-2]->size + t[i-1]->size + q->size );
    poly_t si = poly_mul(q,s[i-1]);
    poly_calcule_deg(si);
    if (si-> deg == -1 && s[i-2]->deg != -1){
      s[i] = s[i-2];
    }
    else if (s[i-2]->deg == -1 && si->deg != -1){
      s[i] = si;
    }
    else{
      poly_add_free(s[i],si,s[i-2]);
    }    
    poly_t ti = poly_mul(t[i-1], q);
    poly_calcule_deg(ti);
    if (ti-> deg == -1 && t[i-2]->deg != -1){
      t[i] = t[i-2];
    }
    else if (t[i-2]->deg == -1 && ti->deg != -1){
      t[i] = ti;
    }
    else{
      poly_add_free(t[i],ti,t[i-2]);
    }    
    i++;
  }
  // on a r1*a + r2*b = r[i-2] = pgcd(a,b)
  // donc on divise par pgcd(a,b) pour avoir r1 et r2
  poly_t pgcd = poly_copy(r[i-2]);
  poly_t q = poly_division(s[i-2],pgcd);
  poly_set(*r1, q);
  q = poly_division(t[i-2],pgcd);
  poly_set(*r2, q);
  // poly_add_free(r1a_r2b,r1a,r2b);
}

poly_t poly_pgcd(poly_t a, poly_t b){
 if (b->deg == -1)
 {
  return a;
 }
 while (poly_is_null(b) == 0)
 {
  poly_t r = poly_remaind(a,b);
  a = b;
  b = r;
 }
 return a;
}
int poly_is_null(poly_t p) {
    for (int i = 0; i < p->size; i++) {
        if (p->coeff[i] != gf_zero()) {
            return 0; 
        }
    }
    return 1;
}
poly_t poly_division(poly_t a, poly_t b) {
    poly_t quo = poly_alloc(poly_deg(a) - poly_deg(b)+1);
    poly_t p = poly_copy(a);
    poly_t q = poly_copy(b);
    gf_t lead_p = poly_tete(p);
    gf_t lead_q = poly_tete(q);
    int degree_diff = poly_deg(p) - poly_deg(q);
    gf_t coef = gf_div(lead_p, lead_q);
    poly_set_coeff(quo,degree_diff,coef);
    poly_calcule_deg(quo);
    poly_t d = poly_mul(quo, q);
    poly_t p_copy = poly_copy(p);
    poly_add_free(p, p, d);
    poly_calcule_deg(p);
    lead_p = poly_tete(p);
    while (poly_deg(p) >= poly_deg(q)) {
        int degree_diff = poly_deg(p) - poly_deg(q);
        gf_t coef = gf_div(lead_p, lead_q);
        poly_t copy = poly_copy(quo);
        poly_t a1 = poly_alloc(degree_diff);
        poly_set_coeff(a1, degree_diff, coef);
        poly_calcule_deg(a1);
        poly_add_free(quo,copy, a1);
        poly_t d = poly_mul(a1, q);
        poly_t p_copy = poly_copy(p);
        poly_add_free(p, p, d);
        poly_calcule_deg(p);
        lead_p = poly_tete(p);
    }
    return quo;
}
poly_t poly_remaind(poly_t a,poly_t b){
  poly_t p = poly_copy(a);
  poly_t q = poly_copy(b);
  if (a->deg > b->deg)
  {
     p = poly_copy(a);
     q = poly_copy(b);  
  }
  else {
     p = poly_copy(b);
     q = poly_copy(a); 
  }
    poly_t quo = poly_alloc(poly_deg(p) - poly_deg(q)+1);
    gf_t lead_p = poly_tete(p);
    gf_t lead_q = poly_tete(q);
    int degree_diff = poly_deg(p) - poly_deg(q);
    gf_t coef = gf_div(lead_p, lead_q);
    poly_set_coeff(quo,degree_diff,coef);
    poly_calcule_deg(quo);
    poly_t d = poly_mul(quo, q);
    poly_t p_copy = poly_copy(p);
    poly_add_free(p, p, d);
    poly_calcule_deg(p);
    lead_p = poly_tete(p);
    while (poly_deg(p) >= poly_deg(q)) {
        int degree_diff = poly_deg(p) - poly_deg(q);
        gf_t coef = gf_div(lead_p, lead_q);
        poly_t copy = poly_copy(quo);
        poly_t a1 = poly_alloc(degree_diff);
        poly_set_coeff(a1, degree_diff, coef);
        poly_calcule_deg(a1);
        poly_add_free(quo,copy, a1);
        poly_t d = poly_mul(a1, q);
        poly_t p_copy = poly_copy(p);
        poly_add_free(p, p_copy, d);
        poly_calcule_deg(p);
        lead_p = poly_tete(p);
    }
    return p;
}
poly_t sqrt_x(poly_t g) {
  int i ;
    // Initialisation de p à X
    poly_t p = poly_alloc(1); // Polynôme de degré 1
    poly_set_coeff(p, 1, gf_unit()); // p = X
    poly_calcule_deg(p);
    poly_t j  = poly_mul(p, p); // p = X mod g
    p = poly_copy(j);
    int iterations = EXT_DEGREE * order - 1;
    for (i = 1; i < iterations; i++) {
      poly_t q = poly_mul(p, p);
      if (q->deg > g->deg)
      {
        p = poly_copy(poly_remaind(q, g)); // p = (p^2) mod g
      }
      else {
        p = poly_copy(q); // p = p^2
      }
    }
    return p; // Retourner sqrt(X)
}

poly_t poly_sqrt_root(poly_t p, poly_t g){
  poly_t *r;
  gf_t *q;
  r = malloc((g->size) * sizeof (poly_t));
  q = malloc((p->size) * sizeof (gf_t));
  int t = order;
  int m = EXT_DEGREE;
  poly_t sq = sqrt_x(g);
  int t_impair = t/2-1;
  int t_pair = (t-1)/2;
  int i,j;

  for ( i = 0; i < t_impair+1; i++)
  {
    poly_t pi = poly_alloc(i);
    poly_set_coeff(pi,i,gf_unit());
    poly_calcule_deg(pi);
    poly_t qi = poly_mul(sq,pi);
    if (qi->deg > g->deg)
    {
      poly_t qi1 = poly_remaind(qi,g);
      r[i] = qi1;
    }
    else
    {
      r[i] = qi;
    }
  }
  int powerint = power(2, m-1);
  for ( i = 0; i < p->size; i++)
  {
    q[i] = gf_pow(p->coeff[i], powerint);
  }
  poly_t q1 = poly_alloc(t_pair+1);
  poly_set_coeff(q1, 0, q[0]);
  poly_calcule_deg(q1);
  for ( i = 1; i < t_pair+1; i++)
  {
    poly_t qi = poly_alloc(i);
    poly_set_coeff(qi, i, q[2*i]);
    poly_calcule_deg(qi);
    poly_add_free(q1,q1,qi);
  }
  if (p->size > 1)
  {
    poly_t q2 = poly_mul_scalar(r[0], q[1]);
    for ( i = 1; i < t_impair+1; i++)
    {
      poly_t qi = poly_mul_scalar(r[i], q[2*i+1]);
      poly_add_free(q2,q2,qi);
    }
    poly_t res = poly_alloc(t*m);
    poly_add_free(res,q1,q2);
    if (res->deg > g->deg)
    {
      poly_t res1 = poly_remaind(res, g);
      return res1;
    }
    else
    {
    return res;
    }    
  }
  if (q1->deg > g->deg)
  {
    poly_t res1 = poly_remaind(q1, g);
    return res1;
  }
  else
  {
    return q1;
  }
}
int power(int base, int degree)
{
    int result = 1;
    int term = base;
    while (degree)
    {
        if (degree & 1)
            result *= term;
        term *= term;
        degree = degree >> 1;
    }
    return result;
}
poly_t poly_pow(poly_t base, int exponent, poly_t mod) {
    // Initialiser le résultat à 1 (polynôme constant égal à 1)
    poly_t result = poly_alloc(0);
    poly_set_coeff(result, 0, gf_unit());

    // Copier la base
    poly_t base_copy = poly_copy(base);

    // Exponentiation rapide
    while (exponent > 0) {
        if (exponent % 2 == 1) { // Si l'exposant est impair
            result = poly_remaind(mod,poly_mul(result, base_copy));
        }
        base_copy = poly_remaind(mod,poly_mul(base_copy, base_copy)); // Base au carré
        exponent /= 2; // Diviser l'exposant par 2
    }

    // Libérer la mémoire utilisée par base_copy
    poly_free(base_copy);

    return result; // Retourner le résultat
}
// euclide etendu pour goppa afin de de determiner a(x) et b(x) tq q(x)*g(x) + beta(x)*p(x) = alpha(x)
// pour cela on utilise l'euclide etendu pour polynome p et g et avec la condition d'arrêt deg(sigma) <= t

poly_t poly_xgcd_goppa(poly_t a, poly_t b){  
  int i,j;
  poly_t *alpha,*beta,*r;
  int t = order /2;
  int size = order * EXT_DEGREE;
  alpha = malloc((size*2) * sizeof (poly_t));
  beta = malloc((size*2) * sizeof (poly_t));
  r = malloc((size*2) * sizeof (poly_t));
  r[0] = poly_copy(a);
  r[1] = poly_copy(b);

  alpha[0] = poly_copy(a);
  alpha[1] = poly_copy(b);
  beta[0] = poly_alloc(0);  // beta[0] = 0
  poly_set_coeff(beta[0], 0, gf_zero());
  poly_calcule_deg(beta[0]);

  beta[1] = poly_alloc(0);  // beta[1] = 1
  poly_set_coeff(beta[1], 0, gf_unit());
  poly_calcule_deg(beta[1]);
  i = 2;
  while (poly_deg(r[i-1]) > t)
  {
    poly_t q = poly_division(r[i-2],r[i-1]);
    poly_t d = poly_alloc(r[i-2]->size + q->size);
    poly_add_free(d,r[i-2],poly_mul(r[i-1],q));
    poly_calcule_deg(d);
    r[i] = poly_alloc(d->size);
    r[i] = poly_copy(d);
    beta[i] = poly_alloc(beta[i-2]->size + beta[i-1]->size);
    poly_t betai = poly_mul(q,beta[i-1]);
    if (beta[i-2]->deg == -1 && betai->deg != -1){
      beta[i] = betai;
    }
    else if (beta[i-2]->deg != -1 && betai->deg == -1){
      beta[i] = beta[i-2];
    }
    else{
      poly_add_free(beta[i],beta[i-2],betai);
    }
    alpha[i] = poly_alloc(r[i]->size);
    alpha[i] = poly_copy(r[i]);
    i++;    
  }
  poly_t sigma = poly_alloc(2*alpha[i-1]->size + 2*beta[i-1]->size + 1);
  poly_t h = poly_alloc(1);
  poly_set_coeff(h, 1, gf_unit());
  poly_calcule_deg(h);
  poly_t u = poly_pow_multiple_2(beta[i-1],a,1);
  poly_calcule_deg(u);
  poly_add_free(sigma,poly_pow_multiple_2(alpha[i-1],a,1),poly_mul(u,h));
  poly_calcule_deg(sigma);
  return sigma;
}


// int poly_is_null(poly_t p) {
//     for (int i = 0; i < p->size; i++) {
//         if (p->coeff[i] != gf_zero()) {
//             return 0; 
//         }
//     }
//     return 1;
// }
poly_t polynome_syndrome(mat_t H, const unsigned long *c) {
 // On alloue un polynôme de degré maximal H.rown - 1
    poly_t S = poly_alloc(H.rown);

    // Parcours de chaque bit j du mot de code
    for (int j = 0; j < H.coln; j++) {
        // On teste si le bit j est à 1 dans c (bitwise access)
        if ((c[j / BITS_PER_LONG] >> (j % BITS_PER_LONG)) & 1) {

            // Si le bit est à 1, on ajoute la colonne j de H au syndrome S
            // Opération dans un corps binaire : addition = XOR
            for (int i = 0; i < H.rown; i++) {
                // L’élément H.coeff[i][j] est ajouté à la position i du syndrome
                // On remplit S en inversant l’ordre : S[rown - i - 1]
                S->coeff[H.rown - i - 1] ^= H.coeff[i][j];
            }
        }
    }

    // Mise à jour du degré réel du polynôme
    poly_calcule_deg(S);

    return S;
}

poly_t poly_pow_multiple_2(poly_t p, poly_t mod, int k) {
    poly_t q = poly_copy(p); 
    for (int i = 0; i < k; i++) {
        poly_t temp = poly_mul(q, q); // q = q^2
        poly_free(q); // Libérer l'ancienne valeur de q
        q = poly_remaind(mod, temp); // Réduction modulo `mod`
        poly_free(temp); // Libérer `temp` après la réduction
    }
// le resultat est le polynome q = p^(2^k) mod mod
    return q;
}
poly_t poly_normalize(poly_t p){
  int i;
  poly_t q = poly_alloc(p->size);
  gf_t a = gf_inv(p->coeff[p->deg]);
  for (i = 0; i < p->size; i++)
  {
    q->coeff[i] = gf_mul(a,p->coeff[i]);
  }
  q->deg = p->deg;
  return q;
}
// Fonction pour trouver toutes les racines de f(X)
int root_finding(poly_t f, gf_t *roots) {
    int d = EXT_DEGREE;
    int k = f->deg;

    f = poly_normalize(f);  // Normaliser f(X)

    // Si f(X) est de degré 1, alors f(X) = (X + r), donc r est la racine
    if (k == 1) {
        roots[0] = f->coeff[0];
        return 1;
    }

    // Initialisation du polynôme T(X) = X^2 + X
    poly_t T = poly_alloc(2);
    poly_set_coeff(T, 2, gf_unit());
    poly_set_coeff(T, 1, gf_unit());
    poly_calcule_deg(T);

    int root_count = 0;

    while (1) {
        // Calcul de U(X) = T(X) + T(X)^2 + T(X)^4 + ... + T(X)^(2^(d-1)) mod f(X)
        poly_t U = poly_pow_multiple_2(T, f, d - 1);

        // Calcul du PGCD B(X) = PGCD(f(X), U(X))
        poly_t B = poly_pgcd(f, U);
        B = poly_normalize(B);

        if (B->deg == 0 || B->deg == f->deg) {
            // Choisir aléatoirement c0 et c1 dans F_q
            gf_t c0 = gf_random();
            gf_t c1 = gf_random();

            // Réinitialisation de T(X) = X^2 + c1*X + c0
            poly_t T_new = poly_alloc(2);
            poly_set_coeff(T_new, 2, gf_unit());
            poly_set_coeff(T_new, 1, c1);
            poly_set_coeff(T_new, 0, c0);
            poly_calcule_deg(T_new);

            // Libération de mémoire et mise à jour de T
            poly_free(T);
            T = T_new;
            continue;
        }

        // Si factorisation réussie, diviser f(X) par B(X)
        poly_t S = poly_division(f, B);

        // Recherche récursive des racines dans B(X) et S(X)
        root_count += root_finding(B, roots + root_count);
        root_count += root_finding(S, roots + root_count);

        // Libération mémoire
        poly_free(U);
        poly_free(B);
        poly_free(S);
        break;
    }

    poly_free(T);
    return root_count;
}
poly_t poly_unit(){
  poly_t p = poly_alloc(1);
  poly_set_coeff(p,1,1);
  poly_calcule_deg(p);
  return p;
}
poly_t poly_srivastava(gf * W, int s, int t) {
	poly_t poly_de_goppa_srivasta, poly1, temp;
	int i, j;

	poly_de_goppa_srivasta = poly_alloc(s * t);
	poly_set_to_zero(poly_de_goppa_srivasta);
	poly_de_goppa_srivasta->coeff[0] = 1;

	poly1 = poly_alloc(1);
	poly_set_to_zero(poly1);

	for (i = 0; i < s; i++) {
		poly1->coeff[1] = 1;
		poly1->coeff[0] = W[i];
		for (j = 0; j < t; j++) {
			//poly_de_goppa_srivasta = poly_mul (poly_de_goppa_srivasta, poly1);
			temp = poly_mul(poly_de_goppa_srivasta, poly1);
			poly_free(poly_de_goppa_srivasta);
			poly_de_goppa_srivasta = temp;
		}
	}

	poly_free(poly1);
	return poly_de_goppa_srivasta;
}
void poly_set_to_unit(poly_t p) {
	memset(p->coeff, 0, p->size * sizeof(gf));
	p->coeff[0] = 1;
	p->deg = 0;
}
