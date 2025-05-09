#include "encapsulation.h"
#include "util.h"
#include "math.h"
#include "key_gen.h"
void xor_long(long *result, const long *u, const long *v, int l)
{
    int i;
    int num_longs = (l + BITS_PER_LONG - 1) / BITS_PER_LONG;
    for (int i = 0; i < num_longs; i++)
    {
        result[i] = u[i] ^ v[i];
    }
}
void encapsulation(unsigned long *c, unsigned long *m, binmat_t G)
{
    int t = order;
    unsigned long *e = calloc(BITS_TO_LONG(code_length), sizeof(unsigned long));
    e = gen_error_vector(code_length, t); // vecteur d'erreur de poids t
    unsigned long *pk = (unsigned long *)calloc(BITS_TO_LONG(code_length), sizeof(unsigned long));
    produit_vector_matrix(pk, m, G);
    xor_long(c, pk, e, code_length);
    // liberation de la mémoire
    free(e);
    free(pk);
}
void encode(unsigned char *ss,const unsigned char *e,binmat_t H){
    produit_vector_matrix(ss,e,H);
}
void encapsulation_fujisaki_okamoto_conversion(unsigned long *c1,unsigned long *c2,const unsigned long *m, binmat_t G)
{
    int t = order;
    int n = code_length;
    int r = (order)*EXT_DEGREE;
    int st = order * pol_deg;
    int errors =  st / 2;
    unsigned long *e = calloc(BITS_TO_LONG(n), sizeof(unsigned long));
    unsigned long *em = calloc(BITS_TO_LONG(2 * n - r), sizeof(unsigned long));
    unsigned long *hem = calloc(BITS_TO_LONG(n - r), sizeof(unsigned long));
    unsigned long *pk = (unsigned long *)calloc(BITS_TO_LONG(code_length), sizeof(unsigned long));
    e = gen_error_vector(code_length, errors); // vecteur d'erreur de poids t
                                          // Copie de e dans le début de em
    print_sequence_long(e, n);     
    copy_bits_exact(em, 0, e, 0, n); // Copier n bits de e → em[0..n-1]
    // Copie de m juste après e
    copy_bits_exact(em, n, m, 0, n - r); // Copier n - r bits de m → em[n..n+(n-r)-1]
    hash_sh3_keccak(em, BITS_TO_LONG(2 * n - r), hem, BITS_TO_LONG(n - r));
    // produit_vector_matrix(c, hem, G);
    produit_vector_matrix(pk, hem, G); // pk ← e · G
    xor_long(c1, pk, e, n);
    xor_long(c2, m, e, n - r);
}
void decapsulation_fujisaki_okamoto_conversion(unsigned long *m,unsigned long *c1,unsigned long *c2,mat_t Hs,binmat_t G,gf_t *z,gf_t *alpha,gf_t *w){
    int n = code_length;
    int r = (order)*EXT_DEGREE;
    unsigned long *c3 = (unsigned long *)calloc(BITS_TO_LONG(n-r), sizeof(unsigned long));
    unsigned long *y = calloc(BITS_TO_LONG(n), sizeof(unsigned long));
    unsigned long *e = calloc(BITS_TO_LONG(n), sizeof(unsigned long));
    unsigned long *em = calloc(BITS_TO_LONG(n + n - r), sizeof(unsigned long));
    unsigned long *hem = calloc(BITS_TO_LONG(n - r), sizeof(unsigned long));
    unsigned long *pk = (unsigned long *)calloc(BITS_TO_LONG(code_length), sizeof(unsigned long));
    unsigned long *m1 = (unsigned long *)calloc(BITS_TO_LONG(code_length), sizeof(unsigned long));
    unsigned long *m2 = (unsigned long *)calloc(BITS_TO_LONG(n-r), sizeof(unsigned long));
    print_sequence_long(c1, n);
    decode_error(y, c1, Hs, z,alpha,w);
    xor_long(e, y, c1, n);
    xor_long(m1, c2, e, n-r);
    // concaténation de e et m1 dans em
    copy_bits_exact(em, 0,       e,   0, n);        // Copier n bits de e → em[0..n-1]
    copy_bits_exact(em, n,       m1,  0, n - r);    // Copier n - r bits de m1 → em[n..n+(n-r)-1] 
    // print_sequence_long(em, n+n-r);
    hash_sh3_keccak(em, BITS_TO_LONG(2 * n - r), hem, BITS_TO_LONG(n - r));
    produit_vector_matrix(pk, hem, G);
    xor_long(c3, pk, e, code_length);
    printf("\n : verification \n");
    printf("\n c1 : \n");
    print_sequence_long(c1, n);
    printf("\n c3 : \n");
    print_sequence_long(c3, n);
    if (compare_ulong_ptrs_nullable(c1, c3) == 0)
    {
        printf("Decapsulation failed\n");
    }
    else
    {
        printf("Decapsulation succeeded\n");
        memcpy(m, m1, BITS_TO_LONG(n - r) * sizeof(unsigned long));
        printf("\n m decoded : \n");
        print_sequence_long(m, n - r);
    }

}