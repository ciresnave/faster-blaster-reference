#include "../test_common.h"

extern void zhegv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *lda,
                   double _Complex *b, int *ldb, double *w, double _Complex *work, int *lwork, double *rwork,
                   int *info);
extern void pzhegv_(int *itype, const char *jobz, const char *uplo, int *n, double _Complex *a, int *ia, int *ja,
                    int *desca, double _Complex *b, int *ib, int *jb, int *descb, double *w,
                    double _Complex *work, int *lwork, double *rwork, int *info);

static void assert_pzhegv_complex_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

static void assert_pzhegv_real_eq(double actual, double expected, const char *label) {
    ASSERT_EQ_DBL(actual, expected, 1.0e-12, label);
}

#define SCALAPACK_PHEGV_FN pzhegv_
#define SCALAPACK_PHEGV_DIRECT_FN zhegv_
#define SCALAPACK_PHEGV_LABEL "pzhegv"
#define SCALAPACK_PHEGV_TYPE double _Complex
#define SCALAPACK_PHEGV_REAL_TYPE double
#define SCALAPACK_PHEGV_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHEGV_ASSERT_COMPLEX_EQ(actual, expected, label) assert_pzhegv_complex_eq((actual), (expected), (label))
#define SCALAPACK_PHEGV_ASSERT_REAL_EQ(actual, expected, label) assert_pzhegv_real_eq((actual), (expected), (label))

#include "scalapack_phegv_test_template.h"

/* End of test_pzhegv_basic.c */