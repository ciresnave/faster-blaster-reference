#include "../test_common.h"

extern void pcgesv_(int *n, int *nrhs, float _Complex *a, int *ia, int *ja, int *desca, int *ipiv,
                    float _Complex *b, int *ib, int *jb, int *descb, int *info);

static void assert_pcgesv_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-5F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-5F, label);
}

#define SCALAPACK_PGESV_LABEL "pcgesv"
#define SCALAPACK_PGESV_TYPE float _Complex
#define SCALAPACK_PGESV_VALUE(real_part, imag_part) csetf((float)(real_part), (float)(imag_part))
#define SCALAPACK_PGESV_ASSERT_EQ(actual, expected, label) assert_pcgesv_eq((actual), (expected), (label))
#define SCALAPACK_PGESV_CALL(n, nrhs, a, ia, ja, desca, ipiv, b, ib, jb, descb, info) \
    pcgesv_((n), (nrhs), (a), (ia), (ja), (desca), (ipiv), (b), (ib), (jb), (descb), (info))

#include "scalapack_pgesv_test_template.h"