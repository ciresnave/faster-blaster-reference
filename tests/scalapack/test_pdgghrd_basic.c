#include "../test_common.h"
#include <math.h>

extern void pdgghrd_(const char *compq, const char *compz, int *n, int *ilo, int *ihi, double *a, int *ia, int *ja,
                     int *desca, double *b, int *ib, int *jb, int *descb, double *q, int *iq, int *jq, int *descq,
                     double *z, int *iz, int *jz, int *descz, int *info);

#define PGGHRD_LABEL "pdgghrd"
#define PGGHRD_REAL_TYPE double
#define PGGHRD_CALL pdgghrd_
#define PGGHRD_ASSERT_REAL_EQ(actual, expected, tol) ASSERT_EQ_DBL((actual), (expected), (tol), (PGGHRD_LABEL " value mismatch"))
#define PGGHRD_ABS(value) fabs(value)

#include "pgghrd_real_test_template.h"

int main(void) {
    PGGHRD_RUN_REAL_TESTS();
    print_test_summary("pdgghrd");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}