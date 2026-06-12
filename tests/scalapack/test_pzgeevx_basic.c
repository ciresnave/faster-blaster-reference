#include "../test_common.h"

extern void zgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                    double _Complex *a, int *lda, double _Complex *w, double _Complex *vl, int *ldvl,
                    double _Complex *vr, int *ldvr, int *ilo, int *ihi, double *scale, double *abnrm,
                    double *rconde, double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info);
extern void pzgeevx_(const char *balanc, const char *jobvl, const char *jobvr, const char *sense, int *n,
                     double _Complex *a, int *ia, int *ja, int *desca, double _Complex *w, double _Complex *vl,
                     int *ldvl, double _Complex *vr, int *ldvr, int *ilo, int *ihi, double *scale, double *abnrm,
                     double *rconde, double *rcondv, double _Complex *work, int *lwork, double *rwork, int *info);

static void assert_pzgeevx_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

static void assert_pzgeevx_real_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PGEEVX_FN pzgeevx_
#define SCALAPACK_PGEEVX_DIRECT_FN zgeevx_
#define SCALAPACK_PGEEVX_LABEL "pzgeevx"
#define SCALAPACK_PGEEVX_TYPE double _Complex
#define SCALAPACK_PGEEVX_REAL_TYPE double
#define SCALAPACK_PGEEVX_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PGEEVX_ASSERT_EQ(actual, expected, label) assert_pzgeevx_eq((actual), (expected), (label))
#define SCALAPACK_PGEEVX_ASSERT_REAL_EQ(actual, expected, label) assert_pzgeevx_real_eq((actual), (expected), (label))

#include "scalapack_pgeevx_test_template.h"
