#include "../test_common.h"

extern void pzhetrs_(const char *uplo, int *n, int *nrhs, double _Complex *a,
                     int *ia, int *ja, int *desca, int *ipiv,
                     double _Complex *b, int *ib, int *jb, int *descb,
                     int *info);

static void assert_pzhetrs_eq(double _Complex actual, double _Complex expected,
                              const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PHETRS_FN pzhetrs_
#define SCALAPACK_PHETRS_LABEL "pzhetrs"
#define SCALAPACK_PHETRS_TYPE double _Complex
#define SCALAPACK_PHETRS_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PHETRS_ASSERT_EQ(actual, expected, label) \
    assert_pzhetrs_eq((actual), (expected), (label))

#include "scalapack_phetrs_test_template.h"