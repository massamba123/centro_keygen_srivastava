#include "decoding.h"

//Bulding of decoding fuction

/*
 * The polynome_syndrome function compute the syndrome S in polynomial form
 *  with inputs a short IV and a Parity matrix H
 */



// void polynome_syndrome(binmat_t H, const unsigned char *mot, poly_t S)
// {
//     int i, j;

//     gf tmp;
//     for (j = 0; j < H.rown; j++)
//     {
//         tmp = 0;
//         for (i = 0; i < H.coln; i++)
//         {
//             tmp ^= gf_mul(mat_coeff(H, j, i), ((gf)mot[i]));
//         }
//         S->coeff[j] = tmp;
//     }
//     poly_calcule_deg(S);
// }

int decode_error(unsigned long *m, long *code_word, mat_t Hs, gf_t *z, gf_t *alpha, gf_t *w) {
    int i, j, k;
    poly_t h, sigma, omega, S;
    poly_t pol,g;
    int st = order * pol_deg;
    S = polynome_syndrome(Hs, code_word);
        printf("\n Degreee : %d \n",S->deg);
    if (S->deg == -1)
    {
        printf("\n Degreee : %d \n",S->deg);
        printf("\n null \n");
        return 0;
    }
    g = poly_alloc(st);
    g->coeff[st] = 1;
    poly_calcule_deg(g);
    poly_eeaux(&sigma, &omega, S, g, st/2);
    poly_calcule_deg(sigma);
    poly_calcule_deg(omega);
    memcpy(m, code_word, code_length);
    gf_t *support = (gf *)malloc(code_length * sizeof(gf));
    for (i = 0; i < code_length; i++)
    {
        support[i] = gf_mul(Hs.coeff[1][i], gf_inv(Hs.coeff[0][i]));
    }
    // Localisation et correction des erreurs
    for (i = 0; i < code_length; i++)
    {
        // Évaluation de sigma en L[i] (position dans le support)
        gf_t tmp = poly_evaluate(sigma, support[i]);
        // Si sigma(L[i]) = 0 alors il y a une erreur à cette position
        if (tmp == 0)
        {
            printf("\n %d \n",0);
            int word_index = i / BITS_PER_LONG;           // index dans le tableau de longs
            int bit_index = i % BITS_PER_LONG;            // position du bit dans le mot
            // Bit flip pour corriger l'erreur
            m[word_index] ^= (1UL << bit_index);
        }
    }
    return 1;
}

// Fonction de calcul du syndrome dans un code Goppa
poly_t compute_syndrome_goppa(const unsigned char *c, gf_t *L, poly_t g) {
    int i;
    int *m = (int *)calloc(code_length, sizeof(int));
    for (size_t i = 0; i < BITS_TO_BYTES(code_length); i++) {
        for (int j = 7; j >= 0; j--) {
            int bit_index = i * 8 + (7 - j);
            if (bit_index < code_length) {
                m[bit_index] = (c[i] >> j) & 1;
            }
        }
    }
    print_sequence(c,code_length);
    printf("\n");
    for ( i = 0; i < code_length; i++)
    {
        printf("%d",m[i]);
    }
    printf("\n");
    // Initialiser le polynôme du syndrome S(X)
    poly_t s = poly_alloc(order-1);
    // Calculer chaque terme et l'ajouter au syndrome
    for (i = 0; i < code_length; i++) {
        if (m[i] == 0) continue; // Si c_i = 0, ignorer
        // Construire p(X) = x - L[i]
        else {
            poly_t p = poly_alloc(1);
            poly_set_coeff(p, 1, gf_unit());
            poly_set_coeff(p, 0, L[i]);
            poly_calcule_deg(p);
            // Calculer l'inverse modulaire : 1 / (x - L[i]) mod g(X)
            poly_t res1 = poly_alloc(order);
            poly_t res2 = poly_alloc(order);
            poly_xgcd(g, p, &res1, &res2);
            if (s->deg == -1)
            {
                s = poly_copy(res2);
            }
            else {
                poly_add_free(s,s, res2);
            }
            }
            poly_calcule_deg(s);
    }
    free(m);

    return s; // Retourne le syndrome
}
// Fonction de calcul du syndrome avec une matrice explicite H
poly_t syndrome(const unsigned char *b, mat_t H) {
    int i, j;
    gf tmp;

    // Initialiser le polynôme du syndrome
    poly_t S = poly_alloc(H.rown);

    // Calcul du syndrome S = H * b^T
    for (j = 0; j < H.rown; j++) {
        tmp = 0;
        for (i = 0; i < H.coln; i++) {
            // Lire le bit i dans `b`
            int byte_index = i / 8;
            int bit_index = i % 8; 
            int bit_value = (b[byte_index] >> bit_index) & 1;
            if (bit_value) { // Si le bit est 1, on applique XOR avec H[j][i]
                tmp ^= H.coeff[j][i];
            }
        }
        S->coeff[j] = tmp;
    }

    // Mettre à jour le degré du polynôme S
    poly_calcule_deg(S);

    // Affichage pour vérification
    printf("\nDegré syndrome = %d\n", S->deg);
    printf("Syndrome polynomial : ");
    poly_display(S, S->size);

}
poly_t cons_syndrome_polynomial(int n, int tt, const char *u, const mat_t H) {
    gf_t s[tt];
    poly_t S = poly_alloc(tt - 1);

    // Convertir `u` en tableau de bits `m`
    int *m = (int *)calloc(code_length, sizeof(int));
    for (size_t i = 0; i < BITS_TO_BYTES(code_length); i++) {
        for (int j = 7; j >= 0; j--) {
            int bit_index = i * 8 + (7 - j);
            if (bit_index < code_length) {
                m[bit_index] = (u[i] >> j) & 1;
            }
        }
    }
    // Initialisation de `s` à 0
    for (int i = 0; i < tt; ++i) {
        s[i] = gf_zero();
    }
    // Calcul du syndrome S = H * c^T
    for (int i = 0; i < tt; ++i) {
        for (int j = 0; j < n; ++j) {
            if (m[j] == 1) {  // Vérification correcte du bit correspondant
                s[i] = gf_add(s[i], H.coeff[i][j]);  // Accumulation avec le XOR
            }
        }
    }
    // Construire le polynôme du syndrome à partir de `s`
    for (int i = 0; i < tt; ++i) {
        poly_set_coeff(S,i, s[i]);
    }
    poly_calcule_deg(S);
    // Libérer la mémoire utilisée
    free(m);
    return S;
}
void encode_message(int k, int n, int m, int t, binmat_t Gbin, int *cw) {
    int msg[8];

    // Convertir l'entier `k` en un tableau de bits `msg`
    for (int i = 0; i < 8; ++i) {
        msg[7 - i] = ((1 << i) & k) >> i;
    }

    // Initialiser le mot de code `cw` à 0
    for (int i = 0; i < n; ++i) {
        cw[i] = 0;
    }

    // Générer le mot de code en utilisant la matrice génératrice binaire
    for (int i = 0; i < n - m * t; ++i) {
        if (msg[i]) {
            for (int j = 0; j < n; ++j) {
                cw[j] = (cw[j] + mat_coeff(Gbin, i, j)) & 1;  // Mod 2
            }
        }
    }
}
void precompute_inverse(gf_t *z, gf_t *L, poly_t g, poly_t **invs) {
    int i;
    
    // Allocation mémoire pour le tableau d'inverses
    *invs = (poly_t *)malloc(code_length * sizeof(poly_t));
    if (*invs == NULL) {
        printf("Erreur : échec de l'allocation mémoire pour invs.\n");
        return;
    }
    
    for (i = 0; i < code_length; i++) {
        // Créer le polynôme (x - L[i])
        poly_t p = poly_alloc(1);
        if (p == NULL) {
            printf("Erreur : échec de l'allocation mémoire pour p.\n");
            return;
        }
        poly_set_coeff(p, 1, gf_unit());
        poly_set_coeff(p, 0, L[i]);
        poly_calcule_deg(p);

        // Allouer les polynômes pour le calcul de l'inverse
        poly_t res1 = poly_alloc(order);
        poly_t res2 = poly_alloc(order);
        if (res1 == NULL || res2 == NULL) {
            printf("Erreur : échec de l'allocation mémoire pour res1 ou res2.\n");
            poly_free(p);
            return;
        }

        // Calcul de l'inverse modulaire : res2 = (x - L[i])^-1 mod g(X)
        poly_xgcd(g, p, &res1, &res2);
        
        // Stocker l'inverse dans le tableau
        (*invs)[i] = res2;

        // Libérer la mémoire des polynômes intermédiaires
        poly_free(res1);
        poly_free(p);
    }
}

mat_t get_invetible_matrix_grom_params(gf_t *w){
    int t = order;
    int s  = pol_deg;
     int i, j, k;
    int st = order * pol_deg;
    poly_t Srivastava;
    poly_t *g, pol1, pol2, temp;
    mat_t H_alter, H_alt, B, C;
    Srivastava = poly_srivastava(w, order, pol_deg);
    C = mat_F_q_ini(st, st);
    //Construction of the Second intermediate matrix
    //printf("\n   Construction of the Second intermediate matrix \n");


    g = (poly_t *)malloc(st * sizeof(poly_t));

    pol1 = poly_alloc(st - 1);
    pol2 = poly_alloc(1);

    for (i = 0; i < order; i++)
    {
        poly_set_to_unit(pol1);
        pol2->coeff[0] = w[i];
        pol2->coeff[1] = 1;
        for (k = 0; k < pol_deg; k++)
        {
            //Store in temp and free to prevent memory leaks
            //			pol1 = poly_mul(pol1, pol2);
            temp = poly_mul(pol1, pol2);
            poly_free(pol1);
            pol1 = temp;
            g[i * pol_deg + k] = poly_quo(Srivastava, pol1);
            poly_calcule_deg(g[i * pol_deg + k]);
        }
    }
    poly_free(Srivastava);
    C = mat_F_q_ini(st, st);
    for (i = 0; i < st; i++)
    {
        for (j = 0; j < st; j++)
        {
            C.coeff[i][j] = g[i]->coeff[j];
        }
    }
     B = matrix_init_identity(st);
    int result = inverse_matrix_mat(&C,&B);
    return B;
}