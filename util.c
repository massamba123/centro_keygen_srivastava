/******************************************************************************************
* BINARY DAGS: Key Encapsulation using binary Dyadic GS Codes.                            *
* This is the binary version of DAGS  submitted to the NIST Post=Quantum Cryptography.    *
* For any other usage , contact the author(s) to ascode_dimmension permission.            *
*******************************************************************************************
*/


#include"util.h"
#include"gf.h"
#include"matrix.h"
#include"rng.h"
#include <string.h>

// Fonction pour ajouter `t` bits dans `c` en fonction des bits à `1` dans `e`
void add_t_bits_to_c(unsigned char *c, int t) {
    unsigned char *e = (unsigned char*)calloc(BITS_TO_BYTES(code_length), sizeof(unsigned char));
    unsigned char *sigma = (unsigned char *)calloc(BITS_TO_BYTES(code_length), sizeof(unsigned char));
    // Générer `e` avec `random_e`
    e = random_e(code_length, 2, t, sigma);

    int count = 0; // Nombre de bits ajoutés

    // Parcourir `e` pour trouver les bits à `1`
    for (int i = 0; i < code_length; i++) {
        int byte_index = i / 8;
        int bit_index = i % 8;

        // Vérifier si le bit `i` est à `1` dans `e`
        if ((e[byte_index] >> bit_index) & 1) {
            // Ajouter ce bit à `c`
            c[byte_index] |= (1 << bit_index);
            count++;

            // Arrêter quand `t` bits ont été ajoutés
            if (count > t) break;
        }
    }

    // Libérer la mémoire
    free(e);
    free(sigma);
}



unsigned char* extend(unsigned char* m, int size1 , int size2){
   int i;
            unsigned char* res = (unsigned char*)calloc(size2,sizeof(unsigned char));
            for (i=0;i< size1;i++) res[i] = m[i];
return res;
}

unsigned char* inv_extend(unsigned char* m, int size1, int size2) {
    // Allocation pour le nouveau tableau
    unsigned char* res = (unsigned char*)calloc(size2, sizeof(unsigned char));
    for (int i = 0; i < size2; i++) {
        res[i] = m[i];
    }
    return res;
}
/*weight computes the weight of a sequence of elements of type unsigned char***********************
  *************************************************************************************************/


int weight(unsigned char *r, int size)
{
	int i = 0, w = 0;
	for (i = 0; i < size; i++)
	{
		if (r[i] != 0)
			w++;
	}
	return w;
}

int bin_weight(unsigned char *r, int size)
{
	int i = 0, w = 0;
	for (i = 0; i < size; i++)
	{
		if ((r[i/8]>>(i%8))&1)
			w++;
	}
	return w;
}

//*END**********************************************************************************************/


/*random_m generate randomly a sequence of size element of F_q*************************************
  *************************************************************************************************/

unsigned char *random_m(int size)
{
	unsigned char *r = (unsigned char *)malloc(size);
	randombytes(r, size);
	return r;
}


/*indice_in_vec test if element is in tab **********************************************************
  *************************************************************************************************/

int indice_in_vec(unsigned int * v, int j, int size){
   int i;
for(i=0;i<size;i++){
            if(v[i] == j) return 1;

  }
return 0;

}
//*END**********************************************************************************************/

/*random_e **************************************************************************************
  *************************************************************************************************/

unsigned char* random_e(int size, int q, int w,  unsigned char* sigma)
{
 
	unsigned char *e = (unsigned char *)calloc(BITS_TO_BYTES(size), sizeof(unsigned char));
	unsigned int *v = (unsigned int *)calloc(size, sizeof(unsigned int));
	int j = 0, k = 0, jeton = 0;

	while (1)
	{


		do
		{
			jeton = (sigma[k + 1] ^ (sigma[k] << 4)) % size;

			k++;
		} while (indice_in_vec(v, jeton, j + 1) == 1); //Only check j elements
		v[j] = jeton;
		e[jeton/8] |= (1ULL << jeton%8);
		jeton = 0;
		j++;
		if (j == w)
				{
					break;
				}
	}
	free(v);
	return e;
}
//*END**********************************************************************************************/



/*compare******************************************************************************************
 *************************************************************************************************/
int  compare(unsigned char* tab1,unsigned char* tab2, int size){
         int i=0;
         for(i=0;i<size;i++){
               if(tab1[i] != tab2[i]) return 0;
         }
         return 1;
}





//*END**********************************************************************************************/

/**
 *
 */
gf sum_vect_element(gf* w,int length){
   gf tmp=0;
   int j=0;
        for (j = 0; j < length; j++)
        {
            tmp ^= w[j];
        }
   return tmp;
}


void set_sk_from_vy(gf * v, gf * y,unsigned char * sk)
{
	memcpy(sk, v, code_length*sizeof(gf_t));
	memcpy(sk+code_length*sizeof(gf_t), y, sizeof(gf_t)*code_length);

}

void set_y_from_uvz(gf * u, gf* v, gf * Z, gf* y){

        gf* z = (gf *)calloc(code_length, sizeof(gf));
        gf pol,aux;
	int i,j;

	for (i = 0; i < n0_val; i++)
	    {
		for (j = 0; j < order; j++)
		{
		    z[i * (order) + j] = Z[i];
		}
	    }
	
        for (i = 0; i <  code_length; i++)
        {
            pol =1;
            for (j = 0; j < order; j++)
            {
		aux = v[i]^u[j];
                pol = gf_mul(pol,aux);
            }
	y[i] = gf_mul(z[i], gf_pow(gf_inv(pol),pol_deg));

        }
        free(z);
}



void set_vy_from_sk(gf* v, gf * y, const unsigned char * sk)
{
	memcpy(v, sk, code_length*sizeof(gf_t));
		//sk += code_length*sizeof(gf_t);
	memcpy(y,sk+code_length*sizeof(gf_t), sizeof(gf_t)*code_length);
	
	
}
int factorial(int n) {
	int f = 1;
	int i;
	if (n == 0 || n == 1) return 1;
	return n * factorial(n-1);
}
int compute_c_n_t(int n,int t) {
	return factorial(n) / factorial(n-t);
}
void generate_random_sequence(unsigned char* r,int l) {
    size_t num_bytes = BITS_TO_BYTES(l);
    for (size_t i = 0; i < num_bytes; i++) {
        r[i] = (unsigned char)(rand() & 0xFF);  // Génère 8 bits aléatoires
    }
}
void char_to_bit(const unsigned char *mot, int *m,int l) {
    for (int i = 0; i < l; i++) {
        int byte_index = i / 8;           // L'octet qui contient le bit
        int bit_index = i % 8;            // La position du bit dans cet octet
        m[i] = (mot[byte_index] >> bit_index) & 1; // Extraire le bit
    }
}
void bit_to_char(const int *m, unsigned char *mot, int l) {
    // Initialiser le tableau `mot` à 0
    for (int i = 0; i < (l + 7) / 8; i++) {
        mot[i] = 0;
    }

    // Parcourir chaque bit de `m` et le placer au bon endroit dans `mot`
    for (int i = 0; i < l; i++) {
        int byte_index = i / 8;  // Trouver l'octet correspondant
        int bit_index = i % 8;   // Trouver la position du bit dans cet octet
        
        if (m[i]) { // Si le bit est 1, on le place correctement
            mot[byte_index] |= (1 << bit_index);
        }
    }
}

void print_sequence(unsigned char* r,int l) {
    size_t num_bytes = BITS_TO_BYTES(l);
    printf("Séquence dans F_2^%d : ", l);
    for (size_t i = 0; i < num_bytes; i++) {
        for (int j = 7; j >= 0; j--) {
            if (i * 8 + (7 - j) < l) {
                printf("%d", (r[i] >> j) & 1);  // Affiche chaque bit
            }
        }
    }
    printf("\n");
}
void print_sequence_long(const unsigned long* r, int l) {
    printf("Séquence dans F_2^%d : ", l);
    unsigned long value = *r;
    for (int i = 0; i < l; i++) {
        int word_index = i / BITS_PER_LONG;
        int bit_index = i % BITS_PER_LONG;
        printf("%lu", (r[word_index] >> bit_index) & 1);
        // if (i % 8 == 0 && i != 0) printf(" ");
    }
    printf("\n");
}
char* generate_one_binary_word(int n, int w) {
    if (w > n) {
        printf("Erreur : le poids ne peut pas dépasser la longueur\n");
        return NULL;
    }

    // Allouer de la mémoire pour le mot binaire (+1 pour le caractère nul)
    char* binary_word = (char*)malloc((n + 1) * sizeof(char));
    if (!binary_word) {
        printf("Erreur d'allocation mémoire\n");
        return NULL;
    }

    // Initialiser tous les bits à '0'
    for (int i = 0; i < n; i++) {
        binary_word[i] = '0';
    }
    binary_word[n] = '\0'; // Terminaison de la chaîne

    // Générer une combinaison aléatoire de w positions à 1
    int* positions = (int*)malloc(w * sizeof(int));
    if (!positions) {
        printf("Erreur d'allocation mémoire\n");
        free(binary_word);
        return NULL;
    }

    // Utiliser une boucle pour sélectionner w indices uniques
    for (int i = 0; i < w; i++) {
        int pos;
        do {
            pos = rand() % n; // Générer une position aléatoire
            int is_unique = 1;

            // Vérifier si la position est déjà utilisée
            for (int j = 0; j < i; j++) {
                if (positions[j] == pos) {
                    is_unique = 0;
                    break;
                }
            }

            if (is_unique) {
                positions[i] = pos;
                break;
            }
        } while (1);
    }

    // Placer des '1' dans les positions sélectionnées
    for (int i = 0; i < w; i++) {
        binary_word[positions[i]] = '1';
    }

    free(positions);
    return binary_word;
}
int binomial_coefficient(int n, int k) {
    if (k > n) return 0;
    if (k == 0 || k == n) return 1;

    int result = 1;
    for (int i = 1; i <= k; i++) {
        result *= n--;
        result /= i;
    }
    return result;
}

// Fonction inverse_binomial
int inverse_binomial(int x, int j) {
    int i = 0;

    // Cherche le plus grand i tel que binomial_coefficient(i, j) <= x
    while (binomial_coefficient(i, j) <= x) {
        if (binomial_coefficient(i + 1, j) > x) {
            return i; // Trouvé
        }
        i++;
    }

    // Retourne -1 si aucune valeur valide n'est trouvée (ne devrait pas arriver)
    return -1;
}
void fixed_weight(char* e, int x) {
    int j = order; // Initialisation du poids
    while (j > 0) {
        int i = inverse_binomial(x, j); // Trouve l'indice i
        if (i < 0) {
            printf("Erreur : inverse_binomial n'a pas trouvé de valeur valide\n");
            free(e);
        }

        // Met le bit correspondant à 1 (opération bit à bit)
        e[i / 8] |= (1 << (7 - (i % 8))); // Active le bit correspondant dans l'octet

        // Mise à jour des variables
        x = x - binomial_coefficient(i, j);
        j = j - 1;
    }

}
void gen_prn(const unsigned char* in, int inLen, unsigned char* out, int outLen) {
    // Vérification des pointeurs d'entrée et de sortie
    if (!in || !out) {
        fprintf(stderr, "Erreur : pointeur NULL passé à gen_prn\n");
        return;
    }

    // Vérification des longueurs
    if (inLen <= 0 || outLen <= 0) {
        fprintf(stderr, "Erreur : longueur invalide passée à gen_prn (inLen = %d, outLen = %d)\n", inLen, outLen);
        return;
    }

    // Appel de FIPS202_SHAKE128 pour générer des octets pseudo-aléatoires
    FIPS202_SHAKE128(in, (unsigned long long)inLen, out, (unsigned long long)outLen);
}
void hash_sh3_keccak(const unsigned long* in, int inLongLen, unsigned long* out, int outLongLen) {
    if (!in || !out) {
        fprintf(stderr, "Erreur : pointeur NULL passé à hash_sh3_keccak\n");
        return;
    }

    const unsigned char* byte_in = (const unsigned char*) in;
    unsigned char* byte_out = (unsigned char*) out;

    int inByteLen = inLongLen * sizeof(unsigned long);
    int outByteLen = outLongLen * sizeof(unsigned long);

    FIPS202_SHAKE128(byte_in, (unsigned long long) inByteLen, byte_out, (unsigned long long) outByteLen);
}

void vector_matrix_mul(const unsigned char *m, const binmat_t G, unsigned char *result) {
    int *c = (int *)calloc(code_length, sizeof(int));
    int *c_r = (int *)calloc(code_length, sizeof(int));

    // Convertir `m` en tableau de bits `c`
    for (size_t i = 0; i < BITS_TO_BYTES(code_length); i++) {
        for (int j = 7; j >= 0; j--) {
            int bit_index = i * 8 + (7 - j);
            if (bit_index < code_length) {
                c[bit_index] = (m[i] >> j) & 1;
            }
        }
    }

    // Effectuer la multiplication vecteur-matrice
    for (int i = 0; i < G.coln; i++) {
        int tmp = 0;
        for (int j = 0; j < G.rown; j++) {
            tmp ^= c[j] * mat_coeff(G, j, i);  // XOR pour addition binaire modulo 2
        }
        c_r[i] = tmp;
    }

    // Convertir `c_r` en tableau de `unsigned char`
    unsigned char *encoded = m_to_char(c_r);

    // Copier les résultats dans `result`
    int byte_count = BITS_TO_BYTES(code_length);
    for (int i = 0; i < byte_count; i++) {
        result[i] = encoded[i];
    }

    // Libérer la mémoire
    free(c);
    free(c_r);
    free(encoded);
}

unsigned char *m_to_char(const int *m) {
    int byte_count = (code_length + 7) / 8;
    unsigned char *result = (unsigned char *)malloc(byte_count * sizeof(unsigned char));

    for (int i = 0; i < byte_count; i++) {
        result[i] = 0;
        for (int j = 0; j < 8; j++) {
            int bit_index = i * 8 + j;
            if (bit_index < code_length) {
                result[i] |= (m[bit_index] << (7 - j));
            }
        }
    }

    return result;
}
// Génère un entier aléatoire entre 0 et max-1
uint32_t rand_mod(uint32_t max) {
    uint32_t x;
    do {
        x = rand();
    } while (x >= (RAND_MAX - (RAND_MAX % max)));
    return x % max;
}
// Génère un vecteur d'erreurs de poids t et de longueur n bits
unsigned long *gen_error_vector(int n, int t) {
    int num_words = (n + BITS_PER_LONG - 1) / BITS_PER_LONG;
    unsigned long *e = calloc(num_words, sizeof(unsigned long));
    if (!e) return NULL;

    int *positions = malloc(t * sizeof(int));
    if (!positions) {
        free(e);
        return NULL;
    }

    int count = 0;
    while (count < t) {
        int pos = rand_mod(n);

        // Vérifie que la position n'est pas déjà utilisée
        bool exists = false;
        for (int i = 0; i < count; i++) {
            if (positions[i] == pos) {
                exists = true;
                break;
            }
        }

        if (!exists) {
            positions[count++] = pos;
            int word_index = pos / BITS_PER_LONG;
            int bit_index = pos % BITS_PER_LONG;
            e[word_index] |= (1UL << bit_index);
        }
    }
    free(positions);
    return e;
}
void copy_bits_exact(unsigned long *dest, int dest_offset,
                     const unsigned long *src, int src_offset,
                     int bit_count) {
    for (int i = 0; i < bit_count; i++) {
        int src_word = (src_offset + i) / BITS_PER_LONG;
        int src_bit  = (src_offset + i) % BITS_PER_LONG;
        int dest_word = (dest_offset + i) / BITS_PER_LONG;
        int dest_bit  = (dest_offset + i) % BITS_PER_LONG;

        unsigned long bit = (src[src_word] >> src_bit) & 1UL;

        dest[dest_word] &= ~(1UL << dest_bit);        // Clear bit
        dest[dest_word] |= (bit << dest_bit);         // Set bit
    }
}
bool compare_ulong_ptrs_nullable(const unsigned long *m, const unsigned long *c) {
    if (m == NULL && c == NULL) return true;
    if (m == NULL || c == NULL) return false;

    int n = code_length;
    int r = order * EXT_DEGREE;
    int limit = n - r;

    for (int i = 0; i < limit; i++) {
        int word_index = i / BITS_PER_LONG;
        int bit_index = i % BITS_PER_LONG;

        // Extraction du bit i de m et c
        int bit_m = (m[word_index] >> bit_index) & 1;
        int bit_c = (c[word_index] >> bit_index) & 1;

        if (bit_m != bit_c) {
            return false; // dès qu'un bit diffère, on retourne false
        }
    }

    return true; // tous les bits sont identiques sur [0..n - r[
}
