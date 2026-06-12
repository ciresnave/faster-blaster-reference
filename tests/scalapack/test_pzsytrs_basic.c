#include "../test_common.h"

extern void pzsytrs_(const char *uplo, int *n, int *nrhs, double _Complex *a,
                     int *ia, int *ja, int *desca, int *ipiv,
                     double _Complex *b, int *ib, int *jb, int *descb, int *info);

static void assert_pzsytrs_eq(double _Complex actual, double _Complex expected,
                              const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PSYTRS_FN pzsytrs_
#define SCALAPACK_PSYTRS_LABEL "pzsytrs"
#define SCALAPACK_PSYTRS_TYPE double _Complex
#define SCALAPACK_PSYTRS_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PSYTRS_ASSERT_EQ(actual, expected, label) assert_pzsytrs_eq((actual), (expected), (label))

#include "scalapack_psytrs_test_template.h"