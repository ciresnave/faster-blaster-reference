/* Deterministic tests for zarno_. */
#include "../test_common.h"

extern void zarno_(int *m, int *n, int *k, double _Complex *a, int *lda, double _Complex *v, int *ldv,
                   double _Complex *h, int *ldh, double _Complex *work, int *info);

static void test_zarno_basic(void) {
    TEST_SUITE("zarno_ basic");

    TEST_CASE("Rejects non-positive dimensions");
    {
        int m = 0;
        int n = 3;
        int k = 1;
        int lda = 3;
        int ldv = 3;
        int ldh = 1;
        int info = 0;
        double _Complex a[9] = {0.0};
        double _Complex v[3] = {0.0};
        double _Complex h[1] = {0.0};
        double _Complex work[3] = {0.0};

        zarno_(&m, &n, &k, a, &lda, v, &ldv, h, &ldh, work, &info);

        ASSERT_EQ_INT(info, -1, "zarno invalid dimensions info");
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
        double _Complex a[9] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0};
        double _Complex v[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        double _Complex h[4] = {1.0, 1.0, 1.0, 1.0};
        double _Complex work[3] = {0.0, 0.0, 0.0};

        zarno_(&m, &n, &k, a, &lda, v, &ldv, h, &ldh, work, &info);

        ASSERT_EQ_INT(info, 0, "zarno successful info");
        ASSERT_EQ_DBL(__real__ v[0], 1.0, 1.0E-12, "zarno V(0,0)");
        ASSERT_EQ_DBL(__real__ v[1], 0.0, 1.0E-12, "zarno V(1,0)");
        ASSERT_EQ_DBL(__real__ v[2], 0.0, 1.0E-12, "zarno V(2,0)");
        ASSERT_EQ_DBL(__real__ v[3], 0.0, 1.0E-12, "zarno V(0,1)");
        ASSERT_EQ_DBL(__real__ v[4], 1.0, 1.0E-12, "zarno V(1,1)");
        ASSERT_EQ_DBL(__real__ v[5], 0.0, 1.0E-12, "zarno V(2,1)");
        ASSERT_EQ_DBL(__real__ h[0], 0.0, 1.0E-12, "zarno H(0,0)");
        ASSERT_EQ_DBL(__real__ h[1], 0.0, 1.0E-12, "zarno H(1,0)");
        ASSERT_EQ_DBL(__real__ h[2], 0.0, 1.0E-12, "zarno H(0,1)");
        ASSERT_EQ_DBL(__real__ h[3], 0.0, 1.0E-12, "zarno H(1,1)");
    }
}

int main(void) {
    test_zarno_basic();
    print_test_summary("zarno_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
