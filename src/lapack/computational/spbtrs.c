/* SPBTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void spbtrs_(const char *uplo, const int *n, const int *kd, const int *nrhs, const float *ab, const int *ldab, float *b,
             const int *ldb, int *info) {
    (void)uplo;
    (void)n;
    (void)kd;
    (void)nrhs;
    (void)ab;
    (void)ldab;
    (void)b;
    (void)ldb;
    if (info != NULL) {
        *info = 0;
    } /* stub: not yet implemented */
}
