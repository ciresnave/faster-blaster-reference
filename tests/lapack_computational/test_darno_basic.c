/* Deterministic tests for darno_. */
#include "../test_common.h"

extern void darno_(int *m, int *n, int *k, double *a, int *lda, double *v, int *ldv, double *h, int *ldh, double *work, int *info);

static void test_darno_basic(void) {
    TEST_SUITE("darno_ basic");

    TEST_CASE("Rejects non-positive dimensions");
    {
        int m = 0;
        int n = 3;
        int k = 1;
        int lda = 3;
        int ldv = 3;
        int ldh = 1;
        int info = 0;
        double a[9] = {0.0};
        double v[3] = {0.0};
        double h[1] = {0.0};
        double work[3] = {0.0};

        darno_(&m, &n, &k, a, &lda, v, &ldv, h, &ldh, work, &info);

        ASSERT_EQ_INT(info, -1, "darno invalid dimensions info");
    }

    TEST_CASE("Builds identity Arnoldi basis and zero Hessenberg");
    {
        int m = 3;
        int n = 3;
        int k = 2;
        int lda = 3;
        int ldv = 3;
        int ldh = 2;
        int info = 0;
        double a[9] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0};
        double v[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double h[4] = {1.0, 1.0, 1.0, 1.0};
        double work[3] = {0.0, 0.0, 0.0};

        darno_(&m, &n, &k, a, &lda, v, &ldv, h, &ldh, work, &info);

        ASSERT_EQ_INT(info, 0, "darno successful info");
        ASSERT_EQ_DBL(v[0], 1.0, 1.0E-12, "darno V(0,0)");
        ASSERT_EQ_DBL(v[1], 0.0, 1.0E-12, "darno V(1,0)");
        ASSERT_EQ_DBL(v[2], 0.0, 1.0E-12, "darno V(2,0)");
        ASSERT_EQ_DBL(v[3], 0.0, 1.0E-12, "darno V(0,1)");
        ASSERT_EQ_DBL(v[4], 1.0, 1.0E-12, "darno V(1,1)");
        ASSERT_EQ_DBL(v[5], 0.0, 1.0E-12, "darno V(2,1)");
        ASSERT_EQ_DBL(h[0], 0.0, 1.0E-12, "darno H(0,0)");
        ASSERT_EQ_DBL(h[1], 0.0, 1.0E-12, "darno H(1,0)");
        ASSERT_EQ_DBL(h[2], 0.0, 1.0E-12, "darno H(0,1)");
        ASSERT_EQ_DBL(h[3], 0.0, 1.0E-12, "darno H(1,1)");
    }
}

int main(void) {
    test_darno_basic();
    print_test_summary("darno_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
