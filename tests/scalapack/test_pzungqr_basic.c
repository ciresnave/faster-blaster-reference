#include "../test_common.h"

extern void zungqr_(int *m, int *n, int *k, double _Complex *a, int *lda,
                    const double _Complex *tau, double _Complex *work, int *lwork, int *info);
extern void pzungqr_(int *m, int *n, int *k, double _Complex *a, int *ia, int *ja, int *desca,
                     const double _Complex *tau, double _Complex *work, int *lwork, int *info);

static void assert_pzungqr_eq(double _Complex actual,
                              double _Complex expected,
                              const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PUNGQR_FN pzungqr_
#define SCALAPACK_PUNGQR_DIRECT_FN zungqr_
#define SCALAPACK_PUNGQR_LABEL "pzungqr"
#define SCALAPACK_PUNGQR_VALUE_TYPE double _Complex
#define SCALAPACK_PUNGQR_VALUE(real_part, imag_part) \
    ((double _Complex)((double)(real_part) + (double)(imag_part) * _Complex_I))
#define SCALAPACK_PUNGQR_ASSERT_EQ(actual, expected, label) \
    assert_pzungqr_eq((actual), (expected), (label))

#include "scalapack_pungqr_test_template.h"
