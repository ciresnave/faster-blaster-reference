/* slatb4 */
#include <blas_reference.h>

#include <ctype.h>
#include <float.h>
#include <math.h>

static void slatb4_constants(float *badc1, float *badc2, float *small, float *large) {
    const float eps = FLT_EPSILON;

    *badc2 = 0.1F / eps;
    *badc1 = sqrtf(*badc2);
    *small = 0.25F * (FLT_MIN / eps);
    *large = 1.0F / *small;
}

static int slatb4_suffix_is(const char *path, char first, char second) {
    return toupper((unsigned char)path[1]) == first && toupper((unsigned char)path[2]) == second;
}

LAPACK_AUX FBR_EXPORT void slatb4_(char *path, int *imat, int *m, int *n, char *type, int *kl, int *ku, float *anorm,
                                   int *mode, float *cndnum, char *dist) {
    float badc1;
    float badc2;
    float small;
    float large;
    const int m_minus_1 = (*m > 0) ? (*m - 1) : 0;
    const int n_minus_1 = (*n > 0) ? (*n - 1) : 0;
    const int mat = (*imat < 0) ? -(*imat) : *imat;

    if (!path || !imat || !m || !n || !type || !kl || !ku || !anorm || !mode || !cndnum || !dist) {
        return;
    }

    slatb4_constants(&badc1, &badc2, &small, &large);

    *dist = 'S';
    *mode = 3;

    if (slatb4_suffix_is(path, 'Q', 'R') || slatb4_suffix_is(path, 'L', 'Q') || slatb4_suffix_is(path, 'Q', 'L') ||
        slatb4_suffix_is(path, 'R', 'Q')) {
        *type = 'N';

        if (*imat == 1) {
            *kl = 0;
            *ku = 0;
        } else if (*imat == 2) {
            *kl = 0;
            *ku = n_minus_1;
        } else if (*imat == 3) {
            *kl = m_minus_1;
            *ku = 0;
        } else {
            *kl = m_minus_1;
            *ku = n_minus_1;
        }

        if (*imat == 5) {
            *cndnum = badc1;
        } else if (*imat == 6) {
            *cndnum = badc2;
        } else {
            *cndnum = 2.0F;
        }

        if (*imat == 7) {
            *anorm = small;
        } else if (*imat == 8) {
            *anorm = large;
        } else {
            *anorm = 1.0F;
        }
    } else if (slatb4_suffix_is(path, 'Q', 'K')) {
        *type = 'N';
        *dist = 'S';

        if (*imat == 2) {
            *kl = 0;
            *ku = 0;
            *cndnum = 2.0F;
            *anorm = 1.0F;
            *mode = 3;
        } else if (*imat == 3) {
            *kl = 0;
            *ku = n_minus_1;
            *cndnum = 2.0F;
            *anorm = 1.0F;
            *mode = 3;
        } else if (*imat == 4) {
            *kl = m_minus_1;
            *ku = 0;
            *cndnum = 2.0F;
            *anorm = 1.0F;
            *mode = 3;
        } else {
            *kl = m_minus_1;
            *ku = n_minus_1;

            if (*imat >= 5 && *imat <= 14) {
                *cndnum = 2.0F;
                *anorm = 1.0F;
                *mode = 3;
            } else if (*imat == 15) {
                *cndnum = badc1;
                *anorm = 1.0F;
                *mode = 3;
            } else if (*imat == 16) {
                *cndnum = badc2;
                *anorm = 1.0F;
                *mode = 3;
            } else if (*imat == 17) {
                *cndnum = badc2;
                *anorm = 1.0F;
                *mode = 2;
            } else if (*imat == 18) {
                *cndnum = 2.0F;
                *anorm = small;
                *mode = 3;
            } else if (*imat == 19) {
                *cndnum = 2.0F;
                *anorm = large;
                *mode = 3;
            }
        }
    } else if (slatb4_suffix_is(path, 'G', 'E')) {
        *type = 'N';

        if (*imat == 1) {
            *kl = 0;
            *ku = 0;
        } else if (*imat == 2) {
            *kl = 0;
            *ku = n_minus_1;
        } else if (*imat == 3) {
            *kl = m_minus_1;
            *ku = 0;
        } else {
            *kl = m_minus_1;
            *ku = n_minus_1;
        }

        if (*imat == 8) {
            *cndnum = badc1;
        } else if (*imat == 9) {
            *cndnum = badc2;
        } else {
            *cndnum = 2.0F;
        }

        if (*imat == 10) {
            *anorm = small;
        } else if (*imat == 11) {
            *anorm = large;
        } else {
            *anorm = 1.0F;
        }
    } else if (slatb4_suffix_is(path, 'G', 'B')) {
        *type = 'N';

        if (*imat == 5) {
            *cndnum = badc1;
        } else if (*imat == 6) {
            *cndnum = 0.1F * badc2;
        } else {
            *cndnum = 2.0F;
        }

        if (*imat == 7) {
            *anorm = small;
        } else if (*imat == 8) {
            *anorm = large;
        } else {
            *anorm = 1.0F;
        }
    } else if (slatb4_suffix_is(path, 'G', 'T')) {
        *type = 'N';
        *kl = (*imat == 1) ? 0 : 1;
        *ku = *kl;

        if (*imat == 3) {
            *cndnum = badc1;
        } else if (*imat == 4) {
            *cndnum = badc2;
        } else {
            *cndnum = 2.0F;
        }

        if (*imat == 5 || *imat == 11) {
            *anorm = small;
        } else if (*imat == 6 || *imat == 12) {
            *anorm = large;
        } else {
            *anorm = 1.0F;
        }
    } else if (slatb4_suffix_is(path, 'P', 'O') || slatb4_suffix_is(path, 'P', 'P')) {
        *type = (char)toupper((unsigned char)path[1]);
        *kl = (*imat == 1) ? 0 : n_minus_1;
        *ku = *kl;

        if (*imat == 6) {
            *cndnum = badc1;
        } else if (*imat == 7) {
            *cndnum = badc2;
        } else {
            *cndnum = 2.0F;
        }

        if (*imat == 8) {
            *anorm = small;
        } else if (*imat == 9) {
            *anorm = large;
        } else {
            *anorm = 1.0F;
        }
    } else if (slatb4_suffix_is(path, 'S', 'Y') || slatb4_suffix_is(path, 'S', 'P')) {
        *type = (char)toupper((unsigned char)path[1]);
        *kl = (*imat == 1) ? 0 : n_minus_1;
        *ku = *kl;

        if (*imat == 7) {
            *cndnum = badc1;
        } else if (*imat == 8) {
            *cndnum = badc2;
        } else {
            *cndnum = 2.0F;
        }

        if (*imat == 9) {
            *anorm = small;
        } else if (*imat == 10) {
            *anorm = large;
        } else {
            *anorm = 1.0F;
        }
    } else if (slatb4_suffix_is(path, 'P', 'B')) {
        *type = 'P';

        if (*imat == 5) {
            *cndnum = badc1;
        } else if (*imat == 6) {
            *cndnum = badc2;
        } else {
            *cndnum = 2.0F;
        }

        if (*imat == 7) {
            *anorm = small;
        } else if (*imat == 8) {
            *anorm = large;
        } else {
            *anorm = 1.0F;
        }
    } else if (slatb4_suffix_is(path, 'P', 'T')) {
        *type = 'P';
        *kl = (*imat == 1) ? 0 : 1;
        *ku = *kl;

        if (*imat == 3) {
            *cndnum = badc1;
        } else if (*imat == 4) {
            *cndnum = badc2;
        } else {
            *cndnum = 2.0F;
        }

        if (*imat == 5 || *imat == 11) {
            *anorm = small;
        } else if (*imat == 6 || *imat == 12) {
            *anorm = large;
        } else {
            *anorm = 1.0F;
        }
    } else if (slatb4_suffix_is(path, 'T', 'R') || slatb4_suffix_is(path, 'T', 'P')) {
        *type = 'N';

        if (mat == 1 || mat == 7) {
            *kl = 0;
            *ku = 0;
        } else if (*imat < 0) {
            *kl = n_minus_1;
            *ku = 0;
        } else {
            *kl = 0;
            *ku = n_minus_1;
        }

        if (mat == 3 || mat == 9) {
            *cndnum = badc1;
        } else if (mat == 4 || mat == 10) {
            *cndnum = badc2;
        } else {
            *cndnum = 2.0F;
        }

        if (mat == 5) {
            *anorm = small;
        } else if (mat == 6) {
            *anorm = large;
        } else {
            *anorm = 1.0F;
        }
    } else if (slatb4_suffix_is(path, 'T', 'B')) {
        *type = 'N';

        if (mat == 2 || mat == 8) {
            *cndnum = badc1;
        } else if (mat == 3 || mat == 9) {
            *cndnum = badc2;
        } else {
            *cndnum = 2.0F;
        }

        if (mat == 4) {
            *anorm = small;
        } else if (mat == 5) {
            *anorm = large;
        } else {
            *anorm = 1.0F;
        }
    }

    if (*n <= 1) {
        *cndnum = 1.0F;
    }
}
