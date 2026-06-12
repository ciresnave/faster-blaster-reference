/* dlatb5 */
#include <blas_reference.h>

#include <ctype.h>
#include <float.h>
#include <math.h>

static void dlatb5_constants(double *badc1, double *badc2, double *small, double *large) {
    const double eps = DBL_EPSILON;

    *badc2 = 0.1 / eps;
    *badc1 = sqrt(*badc2);
    *small = 0.25 * (DBL_MIN / eps);
    *large = 1.0 / *small;
}

LAPACK_AUX FBR_EXPORT void dlatb5_(char *path, int *imat, int *n, char *type, int *kl, int *ku, double *anorm,
                                   int *mode, double *cndnum, char *dist) {
    double badc1;
    double badc2;
    double small;
    double large;
    const int bandwidth = (*n > 0) ? (*n - 1) : 0;

    if (!path || !imat || !n || !type || !kl || !ku || !anorm || !mode || !cndnum || !dist) {
        return;
    }

    dlatb5_constants(&badc1, &badc2, &small, &large);

    *dist = 'S';
    *mode = 3;
    *type = (char)toupper((unsigned char)path[1]);
    *kl = (*imat == 1) ? 0 : bandwidth;
    *ku = *kl;

    if (*imat == 3) {
        *cndnum = 1.0e12;
        *mode = 2;
    } else if (*imat == 4) {
        *cndnum = 1.0e12;
        *mode = 1;
    } else if (*imat == 5) {
        *cndnum = 1.0e12;
    } else if (*imat == 6) {
        *cndnum = badc1;
    } else if (*imat == 7) {
        *cndnum = badc2;
    } else {
        *cndnum = 2.0;
    }

    if (*imat == 8) {
        *anorm = small;
    } else if (*imat == 9) {
        *anorm = large;
    } else {
        *anorm = 1.0;
    }

    if (*n <= 1) {
        *cndnum = 1.0;
    }
}
