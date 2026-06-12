#include "../test_common.h"

extern void pzhesv_(const char *uplo, int *n, int *nrhs, double _Complex *a,
                    int *ia, int *ja, int *desca, int *ipiv,
                    double _Complex *b, int *ib, int *jb, int *descb,
                    double _Complex *work, int *lwork, int *info);

static void assert_pzhesv_eq(double _Complex actual, double _Complex expected,
                             const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PHESV_FN pzhesv_
#define SCALAPACK_PHESV_LABEL "pzhesv"
#define SCALAPACK_PHESV_TYPE double _Complex
#define SCALAPACK_PHESV_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHESV_ASSERT_EQ(actual, expected, label) \
    assert_pzhesv_eq((actual), (expected), (label))

#include "scalapack_phesv_test_template.h"