#include "../test_common.h"

extern void pdgesvd_(const char *jobu, const char *jobvt, int *m, int *n, double *a, int *ia, int *ja, int *desca,
                     double *s, double *u, int *iu, int *ju, int *descu, double *vt, int *ivt, int *jvt,
                     int *descvt, double *work, int *lwork, int *info);

#define PGESVD_LABEL "pdgesvd"
#define PGESVD_REAL_TYPE double
#define PGESVD_CALL pdgesvd_
#define PGESVD_ASSERT_REAL_EQ(actual, expected, tol) ASSERT_EQ_DBL((actual), (expected), (tol), (PGESVD_LABEL " value mismatch"))

#include "pgesvd_real_test_template.h"

int main(void) {
    PGESVD_RUN_REAL_TESTS();
    print_test_summary("pdgesvd");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}