#include "../test_common.h"

extern void zgeev_(const char *jobvl, const char *jobvr, int *n, double _Complex *a, int *lda, double _Complex *w,
                   double _Complex *vl, int *ldvl, double _Complex *vr, int *ldvr, double _Complex *work,
                   int *lwork, double *rwork, int *info);
extern void pzgeev_(const char *jobvl, const char *jobvr, int *n, double _Complex *a, int *ia, int *ja, int *desca,
                    double _Complex *w, double _Complex *vl, int *ivl, int *jvl, int *descvl, double _Complex *vr,
                    int *ivr, int *jvr, int *descvr, double _Complex *work, int *lwork, double *rwork, int *info);

static void assert_pzgeev_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PGEEV_FN pzgeev_
#define SCALAPACK_PGEEV_DIRECT_FN zgeev_
#define SCALAPACK_PGEEV_LABEL "pzgeev"
#define SCALAPACK_PGEEV_TYPE double _Complex
#define SCALAPACK_PGEEV_REAL_TYPE double
#define SCALAPACK_PGEEV_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PGEEV_ASSERT_EQ(actual, expected, label) assert_pzgeev_eq((actual), (expected), (label))

#include "scalapack_pgeev_test_template.h"