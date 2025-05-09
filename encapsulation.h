/******************************************************************************************
* BINARY DAGS: Key Encapsulation using binary Dyadic GS Codes.                            *
* This is the binary version of DAGS  submitted to the NIST Post=Quantum Cryptography.    *
* For any other usage , contact the author(s) to ascode_dimmension permission.            *
*******************************************************************************************
*/

#include <stdlib.h>
#include <stdio.h>
#include <sys/types.h>
#include <stdint.h>
#include <assert.h>
#include "decoding.h" dp
//#include "param.h"

#include "util.h"

#define cus_len 4 // I random pick this number to fullfill parameter

/**
 * @brief Method to perform the encapsulation using public key
 * @param c
 * @param K secret shared
 */
void encapsulation(unsigned long *c, unsigned long *m, binmat_t G);
void encode(unsigned char *ss,const unsigned char *e,binmat_t H);
void encapsulation_fujisaki_okamoto_conversion(unsigned long *c1,unsigned long *c2,const unsigned long *m, binmat_t G);
void xor_long(long *result, const long *u, const long *v, int l);
void encapsulation_fujisaki_okamoto_conversion(unsigned long *c1,unsigned long *c2,const unsigned long *m, binmat_t G);
void decapsulation_fujisaki_okamoto_conversion(unsigned long *m,unsigned long *c1,unsigned long *c2,mat_t Hs,binmat_t G,gf_t *z,gf_t *alpha,gf_t *w);