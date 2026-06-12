#include "../test_common.h"

extern void pzposv_(const char *uplo, int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca,
                    double _Complex *b, int *ib, int *jb, int *descb, int *info);

static void assert_pzposv_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PPOSV_FN pzposv_
#define SCALAPACK_PPOSV_LABEL "pzposv"
#define SCALAPACK_PPOSV_TYPE double _Complex
#define SCALAPACK_PPOSV_VALUE(real_part, imag_part) cset((real_part), (imag_part))
#define SCALAPACK_PPOSV_ASSERT_EQ(actual, expected, label) assert_pzposv_eq((actual), (expected), (label))

#include "scalapack_pposv_test_template.h"