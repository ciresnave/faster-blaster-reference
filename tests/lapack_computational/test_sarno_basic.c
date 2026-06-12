/* Deterministic tests for sarno_. */
#include "../test_common.h"

extern void sarno_(int *m, int *n, int *k, float *a, int *lda, float *v, int *ldv, float *h, int *ldh, float *work,
                   int *info);

static void test_sarno_basic(void) {
    TEST_SUITE("sarno_ basic");

    TEST_CASE("Rejects non-positive dimensions");
    {
        int m = 0;
        int n = 3;
        int k = 1;
        int lda = 3;
        int ldv = 3;
        int ldh = 1;
        int info = 0;
        float a[9] = {0.0F};
        float v[3] = {0.0F};
        float h[1] = {0.0F};
        float work[3] = {0.0F};

        sarno_(&m, &n, &k, a, &lda, v, &ldv, h, &ldh, work, &info);

        ASSERT_EQ_INT(info, -1, "sarno invalid dimensions info");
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
        float a[9] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F, 9.0F};
        float v[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        float h[4] = {1.0F, 1.0F, 1.0F, 1.0F};
        float work[3] = {0.0F, 0.0F, 0.0F};

        sarno_(&m, &n, &k, a, &lda, v, &ldv, h, &ldh, work, &info);

        ASSERT_EQ_INT(info, 0, "sarno successful info");
        ASSERT_EQ_FLT(v[0], 1.0F, 1.0E-6F, "sarno V(0,0)");
        ASSERT_EQ_FLT(v[1], 0.0F, 1.0E-6F, "sarno V(1,0)");
        ASSERT_EQ_FLT(v[2], 0.0F, 1.0E-6F, "sarno V(2,0)");
        ASSERT_EQ_FLT(v[3], 0.0F, 1.0E-6F, "sarno V(0,1)");
        ASSERT_EQ_FLT(v[4], 1.0F, 1.0E-6F, "sarno V(1,1)");
        ASSERT_EQ_FLT(v[5], 0.0F, 1.0E-6F, "sarno V(2,1)");
        ASSERT_EQ_FLT(h[0], 0.0F, 1.0E-6F, "sarno H(0,0)");
        ASSERT_EQ_FLT(h[1], 0.0F, 1.0E-6F, "sarno H(1,0)");
        ASSERT_EQ_FLT(h[2], 0.0F, 1.0E-6F, "sarno H(0,1)");
        ASSERT_EQ_FLT(h[3], 0.0F, 1.0E-6F, "sarno H(1,1)");
    }
}

int main(void) {
    test_sarno_basic();
    print_test_summary("sarno_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
