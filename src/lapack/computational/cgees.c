#include <blas_reference.h>

typedef int (*cgees_select_t)(float_complex *);
typedef int (*cgeesx_select_t)(const float_complex *);

LAPACK_KERNEL FBR_EXPORT void cgees_(char *jobvs, char *sort, cgees_select_t select, int *n, float_complex *a, int *lda,
                                     int *sdim, float_complex *w, float_complex *vs, int *ldvs, float_complex *work,
                                     int *lwork, float *rwork, int *bwork, int *info) {
    char sense = 'N';
    float rconde = 0.0F;
    float rcondv = 0.0F;
    int local_bwork = 0;

    cgeesx_(jobvs, sort, (cgeesx_select_t)select, &sense, n, a, lda, sdim, w, vs, ldvs, &rconde, &rcondv, work, lwork,
            rwork, bwork != NULL ? bwork : &local_bwork, info);

    if (info != NULL && *info <= -5) {
        *info += 1;
    }
}
