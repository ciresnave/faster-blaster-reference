/* Deterministic tests for carno_. */
#include "../test_common.h"

extern void carno_(int *m, int *n, int *k, float _Complex *a, int *lda, float _Complex *v, int *ldv, float _Complex *h,
                   int *ldh, float _Complex *work, int *info);

static void test_carno_basic(void) {
    TEST_SUITE("carno_ basic");

    TEST_CASE("Rejects non-positive dimensions");
    {
        int m = 0;
        int n = 3;
        int k = 1;
        int lda = 3;
        int ldv = 3;
        int ldh = 1;
        int info = 0;
        float _Complex a[9] = {0.0F};
        float _Complex v[3] = {0.0F};
        float _Complex h[1] = {0.0F};
        float _Complex work[3] = {0.0F};

        carno_(&m, &n, &k, a, &lda, v, &ldv, h, &ldh, work, &info);

        ASSERT_EQ_INT(info, -1, "carno invalid dimensions info");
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
        float _Complex a[9] = {1.0F, 2.0F, 3.0F, 4.0F, 5.0F, 6.0F, 7.0F, 8.0F, 9.0F};
        float _Complex v[6] = {0.0F, 0.0F, 0.0F, 0.0F, 0.0F, 0.0F};
        float _Complex h[4] = {1.0F, 1.0F, 1.0F, 1.0F};
        float _Complex work[3] = {0.0F, 0.0F, 0.0F};

        carno_(&m, &n, &k, a, &lda, v, &ldv, h, &ldh, work, &info);

        ASSERT_EQ_INT(info, 0, "carno successful info");
        ASSERT_EQ_FLT(__real__ v[0], 1.0F, 1.0E-6F, "carno V(0,0)");
        ASSERT_EQ_FLT(__real__ v[1], 0.0F, 1.0E-6F, "carno V(1,0)");
        ASSERT_EQ_FLT(__real__ v[2], 0.0F, 1.0E-6F, "carno V(2,0)");
        ASSERT_EQ_FLT(__real__ v[3], 0.0F, 1.0E-6F, "carno V(0,1)");
        ASSERT_EQ_FLT(__real__ v[4], 1.0F, 1.0E-6F, "carno V(1,1)");
        ASSERT_EQ_FLT(__real__ v[5], 0.0F, 1.0E-6F, "carno V(2,1)");
        ASSERT_EQ_FLT(__real__ h[0], 0.0F, 1.0E-6F, "carno H(0,0)");
        ASSERT_EQ_FLT(__real__ h[1], 0.0F, 1.0E-6F, "carno H(1,0)");
        ASSERT_EQ_FLT(__real__ h[2], 0.0F, 1.0E-6F, "carno H(0,1)");
        ASSERT_EQ_FLT(__real__ h[3], 0.0F, 1.0E-6F, "carno H(1,1)");
    }
}

int main(void) {
    test_carno_basic();
    print_test_summary("carno_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
