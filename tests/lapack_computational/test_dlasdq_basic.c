/* Focused tests for dlasdq_ */
#include "../test_common.h"

#include <stdlib.h>

extern void dlasdq_(const char *uplo, int *sqre, int *n, int *ncvt, int *nru, int *ncc, double *d, double *e,
                    double *vt, int *ldvt, double *u, int *ldu, double *c, int *ldc, double *work, int *info);

static void test_dlasdq_basic(void) {
    TEST_SUITE("dlasdq_ basic");

    TEST_CASE("Rejects invalid NCVT");
    {
        char uplo = 'U';
        int sqre = 0;
        int n = 3;
        int ncvt = -1;
        int nru = 0;
        int ncc = 0;
        double d[3] = {-1.0, 2.0, -3.0};
        double e[3] = {0.0};
        double vt[9] = {0.0};
        int ldvt = 3;
        double u[1] = {0.0};
        int ldu = 0;
        double c[1] = {0.0};
        int ldc = 0;
        double work[8] = {0.0};
        int info = 0;

        dlasdq_(&uplo, &sqre, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, work, &info);

        ASSERT_EQ_INT(info, -5, "dlasdq invalid ncvt");
    }

    TEST_CASE("Normalizes singular values to non-negative entries");
    {
        char uplo = 'U';
        int sqre = 0;
        int n = 3;
        int ncvt = 0;
        int nru = 0;
        int ncc = 0;
        double d[3] = {-1.5, 2.0, -3.5};
        double e[3] = {0.0};
        double vt[9] = {0.0};
        int ldvt = 3;
        double u[1] = {0.0};
        int ldu = 0;
        double c[1] = {0.0};
        int ldc = 0;
        double work[8] = {0.0};
        int info = -1;

        dlasdq_(&uplo, &sqre, &n, &ncvt, &nru, &ncc, d, e, vt, &ldvt, u, &ldu, c, &ldc, work, &info);

        ASSERT_EQ_INT(info, 0, "dlasdq active info");
        ASSERT_EQ_DBL(d[0], 1.5, 0.0, "dlasdq abs d0");
        ASSERT_EQ_DBL(d[1], 2.0, 0.0, "dlasdq preserves positive d1");
        ASSERT_EQ_DBL(d[2], 3.5, 0.0, "dlasdq abs d2");
    }
}

int main(void) {
    srand(42);
    test_dlasdq_basic();
    print_test_summary("dlasdq_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
