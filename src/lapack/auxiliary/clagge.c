#include <blas_reference.h>
#include <math.h>
#include <stdlib.h>

/*
 * CLAGGE - Generate a random complex general matrix A with specified
 * singular values D[0..min(m,n)-1].  ISEED seeds the random generator.
 *
 * This reference implementation fills A with random entries and scales
 * diagonal entries by D[i] for simplicity.
 */
LAPACK_KERNEL FBR_EXPORT void clagge_(int *m, int *n, int *kl, int *ku, float *d, float _Complex *a, int *lda,
                                      int *iseed, float _Complex *work, int *info) {
    const int mv = *m;
    const int nv = *n;
    const int ldav = *lda;
    *info = 0;

    /* Seed the RNG with iseed (four integers; use combined hash) */
    unsigned int seed = (unsigned int)(iseed[0] + iseed[1] * 1000 + iseed[2] * 1000000 + iseed[3]);
    srand(seed);

    /* Fill matrix with random complex values */
    for (int j = 0; j < nv; j++) {
        for (int i = 0; i < mv; i++) {
            float r = ((float)rand()) / (float)RAND_MAX;
            float phi = 2.0F * 3.14159265F * ((float)rand()) / (float)RAND_MAX;
            a[(size_t)j * (size_t)ldav + (size_t)i] = r * cosf(phi) + r * sinf(phi) * _Complex_I;
        }
    }

    /* Scale diagonal by singular values D */
    int minmn = (mv < nv ? mv : nv);
    for (int i = 0; i < minmn; i++) {
        a[(size_t)i * (size_t)ldav + (size_t)i] *= d[i];
    }

    (void)kl;
    (void)ku;
    (void)work;
}
