#include "../test_common.h"

extern void psgeequ_(int *m, int *n, const float *a, int *ia, int *ja, int *desca,
                     float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);

static void assert_psgeequ_eq(float actual, float expected, const char *label) {
    ASSERT_EQ_FLT(actual, expected, 1.0e-6F, label);
}

#define SCALAPACK_PGEEQU_LABEL "psgeequ"
#define SCALAPACK_PGEEQU_TYPE float
#define SCALAPACK_PGEEQU_REAL_TYPE float
#define SCALAPACK_PGEEQU_VALUE(real_part, imag_part) ((float)(real_part))
#define SCALAPACK_PGEEQU_REAL_VALUE(value) value##F
#define SCALAPACK_PGEEQU_ASSERT_EQ(actual, expected, label) assert_psgeequ_eq((actual), (expected), (label))
#define SCALAPACK_PGEEQU_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))
#define SCALAPACK_PGEEQU_CALL(m, n, a, ia, ja, desca, r, c, rowcnd, colcnd, amax, info) \
    psgeequ_((m), (n), (a), (ia), (ja), (desca), (r), (c), (rowcnd), (colcnd), (amax), (info))

#include "scalapack_pgeequ_test_template.h"
