#include "../test_common.h"

extern void psgesdd_(const char *jobz, int *m, int *n, float *a, int *ia, int *ja, int *desca, float *s, float *u,
                     int *iu, int *ju, int *descu, float *vt, int *ivt, int *jvt, int *descvt, float *work,
                     int *lwork, int *iwork, int *info);

#define PGESDD_LABEL "psgesdd"
#define PGESDD_REAL_TYPE float
#define PGESDD_CALL psgesdd_
#define PGESDD_ASSERT_REAL_EQ(actual, expected, tol) ASSERT_EQ_FLT((actual), (expected), (tol), (PGESDD_LABEL " value mismatch"))

#include "pgesdd_real_test_template.h"

int main(void) {
    PGESDD_RUN_REAL_TESTS();
    print_test_summary("psgesdd");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}