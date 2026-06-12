/* slatb5 */
#include <blas_reference.h>

#include <ctype.h>
#include <float.h>
#include <math.h>

static void slatb5_constants(float *badc1, float *badc2, float *small, float *large) {
    const float eps = FLT_EPSILON;

    *badc2 = 0.1F / eps;
    *badc1 = sqrtf(*badc2);
    *small = 0.25F * (FLT_MIN / eps);
    *large = 1.0F / *small;
}

LAPACK_AUX FBR_EXPORT void slatb5_(char *path, int *imat, int *n, char *type, int *kl, int *ku, float *anorm, int *mode,
                                   float *cndnum, char *dist) {
    float badc1;
    float badc2;
    float small;
    float large;
    const int bandwidth = (*n > 0) ? (*n - 1) : 0;

    if (!path || !imat || !n || !type || !kl || !ku || !anorm || !mode || !cndnum || !dist) {
        return;
    }

    slatb5_constants(&badc1, &badc2, &small, &large);

    *dist = 'S';
    *mode = 3;
    *type = (char)toupper((unsigned char)path[1]);
    *kl = (*imat == 1) ? 0 : bandwidth;
    *ku = *kl;

    if (*imat == 3) {
        *cndnum = 1.0e4F;
        *mode = 2;
    } else if (*imat == 4) {
        *cndnum = 1.0e4F;
        *mode = 1;
    } else if (*imat == 5) {
        *cndnum = 1.0e4F;
    } else if (*imat == 6) {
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

    if (*n <= 1) {
        *cndnum = 1.0F;
    }
}
