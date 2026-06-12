/* Test for dgdmm_ - smoke test */
#include "../test_common.h"
#include <stdlib.h>

extern void dgdmm_(int *m, int *n, double *d, double *a, int *lda, double *result, int *ldresult, int *info);

static void test_dgdmm_basic(void) {
    TEST_SUITE("dgdmm_ basic");

    TEST_CASE("scales each row into the output matrix");
    {
        int m = 2;
        int n = 2;
        int lda = 3;
        int ldresult = 3;
        double d[2] = {10.0, -1.0};
        double a[6] = {1.0, 2.0, 7.0, 3.0, 4.0, 7.0};
        double result[6] = {99.0, 99.0, 77.0, 99.0, 99.0, 77.0};
        int info = -1;

        dgdmm_(&m, &n, d, a, &lda, result, &ldresult, &info);
        ASSERT_EQ_INT(info, 0, "info");
        ASSERT_EQ_DBL(result[0], 10.0, 0.0, "col 0 row 0");
        ASSERT_EQ_DBL(result[1], -2.0, 0.0, "col 0 row 1");
        ASSERT_EQ_DBL(result[3], 30.0, 0.0, "col 1 row 0");
        ASSERT_EQ_DBL(result[4], -4.0, 0.0, "col 1 row 1");
        ASSERT_EQ_DBL(result[2], 77.0, 0.0, "guard 0");
        ASSERT_EQ_DBL(result[5], 77.0, 0.0, "guard 1");
    }

    TEST_CASE("reports invalid leading dimensions");
    {
        int m = 2;
        int n = 1;
        int lda = 1;
        int ldresult = 2;
        double d[2] = {1.0, 1.0};
        double a[2] = {1.0, 2.0};
        double result[2] = {8.0, 9.0};
        int info = 0;

        dgdmm_(&m, &n, d, a, &lda, result, &ldresult, &info);
        ASSERT_EQ_INT(info, -5, "invalid lda");

        lda = 2;
        ldresult = 1;
        info = 0;
        dgdmm_(&m, &n, d, a, &lda, result, &ldresult, &info);
        ASSERT_EQ_INT(info, -7, "invalid ldresult");
    }
}

int main(void) {
    srand(42);
    test_dgdmm_basic();
    print_test_summary("dgdmm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
