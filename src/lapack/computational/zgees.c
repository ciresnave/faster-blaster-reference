#include <blas_reference.h>

typedef int (*zgees_select_t)(double_complex *);
typedef int (*zgeesx_select_t)(const double_complex *);

LAPACK_KERNEL FBR_EXPORT void zgees_(char *jobvs, char *sort, zgees_select_t select, int *n, double_complex *a,
                                     int *lda, int *sdim, double_complex *w, double_complex *vs, int *ldvs,
                                     double_complex *work, int *lwork, double *rwork, int *bwork, int *info) {
    char sense = 'N';
    double rconde = 0.0;
    double rcondv = 0.0;
    int local_bwork = 0;

    zgeesx_(jobvs, sort, (zgeesx_select_t)select, &sense, n, a, lda, sdim, w, vs, ldvs, &rconde, &rcondv, work, lwork,
            rwork, bwork != NULL ? bwork : &local_bwork, info);

    if (info != NULL && *info <= -5) {
        *info += 1;
    }
}
