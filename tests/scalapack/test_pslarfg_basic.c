#include "../test_common.h"

extern void slarfg_(int *n, float *alpha, float *x, int *incx, float *tau);
extern void pslarfg_(int *n, float *alpha, int *iax, int *jax, float *x, int *ix, int *jx, int *descx,
                     int *incx, float *tau);

static void assert_pslarfg_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PLARFG_FN pslarfg_
#define SCALAPACK_PLARFG_DIRECT_FN slarfg_
#define SCALAPACK_PLARFG_LABEL "pslarfg"
#define SCALAPACK_PLARFG_VALUE_TYPE float
#define SCALAPACK_PLARFG_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PLARFG_ASSERT_EQ(actual, expected, label) assert_pslarfg_eq((actual), (expected), (label))

#include "scalapack_plarfg_test_template.h"