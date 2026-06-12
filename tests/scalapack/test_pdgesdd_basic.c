#include "../test_common.h"

extern void pdgesdd_(const char *jobz, int *m, int *n, double *a, int *ia, int *ja, int *desca, double *s, double *u,
                     int *iu, int *ju, int *descu, double *vt, int *ivt, int *jvt, int *descvt, double *work,
                     int *lwork, int *iwork, int *info);

#define PGESDD_LABEL "pdgesdd"
#define PGESDD_REAL_TYPE double
#define PGESDD_CALL pdgesdd_
#define PGESDD_ASSERT_REAL_EQ(actual, expected, tol) ASSERT_EQ_DBL((actual), (expected), (tol), (PGESDD_LABEL " value mismatch"))

#include "pgesdd_real_test_template.h"

int main(void) {
    PGESDD_RUN_REAL_TESTS();
    print_test_summary("pdgesdd");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}