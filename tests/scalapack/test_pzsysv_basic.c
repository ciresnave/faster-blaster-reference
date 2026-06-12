#include "../test_common.h"

extern void pzsysv_(const char *uplo, int *n, int *nrhs, double _Complex *a,
                    int *ia, int *ja, int *desca, int *ipiv,
                    double _Complex *b, int *ib, int *jb, int *descb,
                    double _Complex *work, int *lwork, int *info);

static void assert_pzsysv_eq(double _Complex actual, double _Complex expected,
                             const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PSYSV_FN pzsysv_
#define SCALAPACK_PSYSV_LABEL "pzsysv"
#define SCALAPACK_PSYSV_TYPE double _Complex
#define SCALAPACK_PSYSV_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PSYSV_ASSERT_EQ(actual, expected, label) assert_pzsysv_eq((actual), (expected), (label))

#include "scalapack_psysv_test_template.h"