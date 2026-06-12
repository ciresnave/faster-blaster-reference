#include "../test_common.h"
#include <math.h>

extern void psgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, float *a, int *ia, int *ja,
                     int *desca, float *b, int *ib, int *jb, int *descb, float *q, int *iq, int *jq, int *descq,
                     float *z, int *iz, int *jz, int *descz, int *info);

#define PGGHRD_LABEL "psgghrd"
#define PGGHRD_REAL_TYPE float
#define PGGHRD_CALL psgghrd_
#define PGGHRD_ASSERT_REAL_EQ(actual, expected, tol) ASSERT_EQ_FLT((actual), (expected), (tol), (PGGHRD_LABEL " value mismatch"))
#define PGGHRD_ABS(value) fabsf(value)

#include "pgghrd_real_test_template.h"

int main(void) {
    PGGHRD_RUN_REAL_TESTS();
    print_test_summary("psgghrd");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}