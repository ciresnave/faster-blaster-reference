#include "../test_common.h"

extern void pcgeequ_(int *m, int *n, const float _Complex *a, int *ia, int *ja, int *desca,
                     float *r, float *c, float *rowcnd, float *colcnd, float *amax, int *info);

static void assert_pcgeequ_eq(float _Complex actual, float _Complex expected, const char *label) {
    ASSERT_EQ_FLT(crealf(actual), crealf(expected), 1.0e-6F, label);
    ASSERT_EQ_FLT(cimagf(actual), cimagf(expected), 1.0e-6F, label);
}

#define SCALAPACK_PGEEQU_LABEL "pcgeequ"
#define SCALAPACK_PGEEQU_TYPE float _Complex
#define SCALAPACK_PGEEQU_REAL_TYPE float
#define SCALAPACK_PGEEQU_VALUE(real_part, imag_part) csetf((float)(real_part), (float)(imag_part))
#define SCALAPACK_PGEEQU_REAL_VALUE(value) value##F
#define SCALAPACK_PGEEQU_ASSERT_EQ(actual, expected, label) assert_pcgeequ_eq((actual), (expected), (label))
#define SCALAPACK_PGEEQU_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0e-6F, (label))
#define SCALAPACK_PGEEQU_CALL(m, n, a, ia, ja, desca, r, c, rowcnd, colcnd, amax, info) \
    pcgeequ_((m), (n), (a), (ia), (ja), (desca), (r), (c), (rowcnd), (colcnd), (amax), (info))

#include "scalapack_pgeequ_test_template.h"
