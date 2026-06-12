#include "../test_common.h"

extern void pzgesv_(int *n, int *nrhs, double _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                    double _Complex *b, int *ib, int *jb, int *descb, int *info);

static void assert_pzgesv_eq(double _Complex actual, double _Complex expected, const char *label) {
    ASSERT_EQ_DBL(creal(actual), creal(expected), 1.0e-12, label);
    ASSERT_EQ_DBL(cimag(actual), cimag(expected), 1.0e-12, label);
}

#define SCALAPACK_PGESV_LABEL "pzgesv"
#define SCALAPACK_PGESV_TYPE double _Complex
#define SCALAPACK_PGESV_VALUE(real_part, imag_part) cset((double)(real_part), (double)(imag_part))
#define SCALAPACK_PGESV_ASSERT_EQ(actual, expected, label) assert_pzgesv_eq((actual), (expected), (label))
#define SCALAPACK_PGESV_CALL(n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info) \
    pzgesv_((n), (nrhs), (a), (ia), (ja), (desca), (ipiv), (b), (ib), (jb), (descb), (info))

#include "scalapack_pgesv_test_template.h"