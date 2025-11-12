/******************************************************************************************
 * BINARY DAGS: Key Encapsulation using binary Dyadic GS Codes.                            *
 * This is the binary version of DAGS  submitted to the NIST Post=Quantum Cryptography.    *
 * For any other usage , contact the author(s) to ascode_dimmension permission.            *
 *******************************************************************************************
 */

#include "key_gen.h"
#include "gf.h"

int disjoint_test(gf_t *u, gf_t *v)
{
	int i, j;
	for (i = 0; i < (order); i++)
	{
		for (j = 0; j < code_length; j++)
		{
			if (u[i] == v[j])
			{
				return -1;
			}
		}
	}
	return 0;
}

int Test_disjoint(gf_t *L, int n)
{
	int i, j;
	for (i = 0; i < n; i++)
	{
		for (j = i + 1; j < n; j++)
		{
			if (L[i] == L[j])
			{
				return -1;
			}
		}
	}
	return 0;
}

void generate_random_vector(int m, gf_t *vect)
{
	int i, j, v;
	gf_t tmp;
	gf_t *U;
	U = (gf_t *)calloc(gf_card(), sizeof(gf_t));
	unsigned char *random_bytes = malloc(gf_card() * sizeof(gf_t));
	randombytes(random_bytes, gf_card() * sizeof(gf_t));
	U[0] = 1;
	for (i = 1; i < gf_card(); i++)
	{
		U[i] = i;
	}
	for (j = 1; j < gf_card(); j++)
	{

		v = ((gf_t *)random_bytes)[j] % (j + 1);
		tmp = U[j];
		U[j] = U[v + 1];
		U[v + 1] = tmp;
	}

	memcpy(vect, U + 1, (m) * sizeof(gf_t));

	free(U);
	free(random_bytes);
}
gf_t radom_element()
{
	unsigned char random_byte;
	randombytes(&random_byte, sizeof(unsigned char));
	return (gf_t)(random_byte % gf_ord());
}
gf_t radom_nonzero_element()
{
	gf_t a;
	do
	{
		unsigned char random_byte;
		randombytes(&random_byte, sizeof(unsigned char));
		a = (gf_t)(random_byte % gf_ord());
	} while (a == gf_zero());
	return a;
}
void init_random_element(gf_t *U)
{
	int i, j, v;
	gf_t tmp;
	unsigned char *random_bytes = 0;
	random_bytes = malloc(gf_ord() * sizeof(gf_t));
	randombytes(random_bytes, gf_ord() * sizeof(gf_t));

	for (i = 0; i <= gf_ord(); i++)
	{
		U[i] = i;
	}

	for (j = 1; j < gf_ord(); j++)
	{

		v = ((gf_t *)random_bytes)[j] % (j + 1);
		tmp = U[j];
		U[j] = U[v + 1];
		U[v + 1] = tmp;
	}

	free(random_bytes);
}

void Remove_From_U(gf_t elt, gf_t *U)
{
	int k;
	for (k = 0; k <= gf_ord(); k++)
	{
		if (U[k] == elt)
		{
			U[k] = 0;
			break;
		}
	}
}

void cauchy_support_centro(gf_t *z, gf_t *alpha, gf_t *w)
{
	int i, b;
	gf_t *U, *beta;
	int test_u = 0, test_v = 0, test_u_inter_v = 0;
	U = (gf_t *)calloc(gf_card(), sizeof(gf_t));
	beta = (gf_t *)calloc(code_length / order, sizeof(gf_t));
	gf_t alpha_b = 1;
	do
	{
		init_random_element(U);
		for (i = 0; i < order / 2; i++)
		{
			w[i] = U[i + 1];
			w[order - 1 - i] = w[i] ^ alpha_b;
			Remove_From_U(w[i], U);
			Remove_From_U(w[order - 1 - i], U);
		}
		for (b = 0; b < code_length / order; b++)
		{
			for (i = 0; i < order / 2; i++)
			{
				alpha[b * order + i] = U[order + b * order + i];
				alpha[b * order + order - 1 - i] = alpha[b * order + i] ^ alpha_b;
				Remove_From_U(alpha[b * order + i], U);
				Remove_From_U(alpha[b * order + order - 1 - i], U);
			}
		}
		test_u = Test_disjoint(alpha, code_length);
		test_v = Test_disjoint(w, order);
		test_u_inter_v = disjoint_test(w, alpha);
	} while ((test_u != 0) || (test_v != 0) || (test_u_inter_v != 0));
	for (b = 0; b < code_length / order; b++)
	{
		for (i = 0; i < order / 2; i++)
		{
			gf_t new_z = radom_nonzero_element();
			z[b * order + i] = new_z;
			z[b * order + order - 1 - i] = z[b * order + i];
		}
	}
}
mat_t power_srivastava_matrix(mat_t H, int power)
{
	mat_t Hp;
	int i, j;
	Hp = mat_F_q_ini(H.rown, H.coln);
	for (i = 0; i < H.rown; i++)
	{
		for (j = 0; j < H.rown; j++)
		{
			Hp.coeff[i][j] = gf_pow(H.coeff[i][j], power);
		}
	}
	return Hp;
}
mat_t build_parit_check_srivastava_code(gf_t *z, gf_t *alpha, gf_t *w, int s)
{
	mat_t H0;
	mat_t H;
	int n = code_length;
	int i, j, k;
	H0 = mat_F_q_ini(order, n);
	QC_secret_matrix(H0, w, alpha);
	H = mat_F_q_ini(s *order, code_length);
	for (i = 0; i < order; i++)
	{
		for (j = 0; j < n; j++)
		{
			H.coeff[i][j] = gf_mul(z[j], H0.coeff[i][j]);
		}
	}
	for (k = 1; k < s; k++)
	{
		for (i = 0; i < order; i++)
		{
			for (j = 0; j < n; j++)
			{
				H.coeff[k * order + i][j] = gf_mul(z[j], gf_pow(H0.coeff[i][j], k + 1));
			}
		}
	}
	return H;
}
/*
 * The function key_pair generates the public key and the
 * secret key which will be stored in files
 */
int key_pair_centro(binmat_t Hs, binmat_t *R, mat_t H, gf_t *alpha, gf_t *z, gf_t *w,int s)
{
	gf_t alpha_b = 1;
	mat_t Hk;
	binmat_t H1;
	int return_value = 1;
	gf_init(EXT_DEGREE);
	int n = code_length;
	int r = (order)*EXT_DEGREE;
	Hk = mat_F_q_ini(s * order, code_length);
	H1 = mat_ini(mst, code_length);
	// cauchy_support_centro(z, alpha, w);
	// Hk=build_parit_check_srivastava_code(z, alpha,w,s);
	// secret_sym_bin_matrix_srivastava(H1,Hk);
	while (return_value != H1.rown)
	{
	generate_constrained_elements(gf_card(), order, n, 1, w, alpha,z);
	// Hk=build_parit_check_srivastava_code(z, alpha,w,s);
	// secret_sym_bin_matrix_srivastava(H1,Hk);
	secret_dyadic_bin_matrix(H1,w,alpha,z);
	return_value = gausselim(H1);
	}
	*R = mat_ini(n-r, n);
	G_mat_pub(*R,H1);
	// aff_bin_mat_latex(H1,"H=");
	return 0;
}
void sha3_keccak()
{
	const char *message = "Hello, SHA3!";
	size_t message_length = strlen(message);
	unsigned char hash[32]; // SHA3-256 génère 32 octets

	// Libérer les ressources
}
// Fonction pour générer un entier aléatoire entre 0 et q-1
gf_t random_mod_q(int q) {
    gf_t r;
    do {
        r = rand() % q;
    } while (r == 0);
    return r;
}

void generate_constrained_elements(
	int q, int r,int n, gf_t alpha, gf_t *z, gf_t *L,gf_t *omega)
{
	if (r % 2 != 0 || code_length % order != 0 || order % 2 != 0) {
		printf("Erreur : paramètres invalides (pairs ou divisibilité).\n");
		exit(1);
	}

	char *used = (char *)calloc(q, sizeof(char));
	if (!used) {
		printf("Erreur d'allocation mémoire.\n");
		exit(1);
	}

	// Génération de z
	for (int i = 0; i < r / 2; i++) {
		gf_t candidate, candidate_image;
		do {
			candidate = random_mod_q(q);
			candidate_image = candidate ^ alpha;
		} while (
			candidate == 0 || 
    candidate_image == 0 ||       // 🔥 IMPORTANT
    candidate == candidate_image ||
    used[candidate] || used[candidate_image]
			);

		z[i] = candidate;
		z[r - 1 - i] = candidate_image;
		used[candidate] = 1;
		used[candidate_image] = 1;
	}
	int num_blocks = code_length / order;
	for (int b = 0; b < num_blocks; b++) {
		for (int j = 0; j < order / 2; j++) {
			gf_t candidate, candidate_image;
			do {
				candidate = random_mod_q(q);
				candidate_image = candidate ^ alpha;
			} while (
				candidate == 0 || 
    candidate_image == 0 || 
    candidate == candidate_image ||
    used[candidate] || used[candidate_image]
				);

			L[b * order + j] = candidate;
			L[b * order + (order - 1 - j)] = candidate_image;
			used[candidate] = 1;
			used[candidate_image] = 1;
		}
	}
for (int b = 0; b < code_length / order; b++)
	{
		for (int i = 0; i < order / 2; i++)
		{
			gf_t new_z = radom_nonzero_element();
			omega[b * order + i] = new_z;
			omega[b * order + order - 1 - i] = omega[b * order + i];
		}
	}
	free(used);
}
