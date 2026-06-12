#include "../test_common.h"

extern void psgesvd_(const char *jobu, const char *jobvt, int *m, int *n, float *a, int *ia, int *ja, int *desca,
                     float *s, float *u, int *iu, int *ju, int *descu, float *vt, int *ivt, int *jvt, int *descvt,
                     float *work, int *lwork, int *info);

#define PGESVD_LABEL "psgesvd"
#define PGESVD_REAL_TYPE float
#define PGESVD_CALL psgesvd_
#define PGESVD_ASSERT_REAL_EQ(actual, expected, tol) ASSERT_EQ_FLT((actual), (expected), (tol), (PGESVD_LABEL " value mismatch"))

#include "pgesvd_real_test_template.h"

int main(void) {
    PGESVD_RUN_REAL_TESTS();
    print_test_summary("psgesvd");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}