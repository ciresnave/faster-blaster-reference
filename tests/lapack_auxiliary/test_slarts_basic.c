/* Tests for slarts_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slarts_(int *m, int *n, int *ks, float *d, float *e, float *a, int *lda, float *c, float *s);

static void test_slarts_basic(void) {
    TEST_SUITE("slarts_ basic");

    TEST_CASE("Applies the current Givens update to d and e");
    {
        int m = 3;
        int n = 3;
        int ks = 0;
        int lda = 1;
        float c = 0.0F;
        float s = 1.0F;
        float d[3] = {1.0F, 2.0F, 5.0F};
        float e[3] = {3.0F, 4.0F, 6.0F};
        float a[1] = {0.0F};

        slarts_(&m, &n, &ks, d, e, a, &lda, &c, &s);

        ASSERT_EQ_FLT(d[0], 3.0F, 0.0F, "slarts d0 rotated from e0");
        ASSERT_EQ_FLT(d[1], 4.0F, 0.0F, "slarts d1 rotated from e1");
        ASSERT_EQ_FLT(d[2], 5.0F, 0.0F, "slarts d2 unchanged");
        ASSERT_EQ_FLT(e[0], -1.0F, 0.0F, "slarts e0 rotated from d0");
        ASSERT_EQ_FLT(e[1], -2.0F, 0.0F, "slarts e1 rotated from d1");
        ASSERT_EQ_FLT(e[2], 6.0F, 0.0F, "slarts e2 unchanged");
    }

    TEST_CASE("Nonpositive dimensions leave d and e unchanged");
    {
        int m = 0;
        int n = 3;
        int ks = 0;
        int lda = 1;
        float c = 0.6F;
        float s = 0.8F;
        float d[2] = {7.0F, 8.0F};
        float e[2] = {9.0F, 10.0F};
        float a[1] = {0.0F};

        slarts_(&m, &n, &ks, d, e, a, &lda, &c, &s);

        ASSERT_EQ_FLT(d[0], 7.0F, 0.0F, "slarts quick return d0");
        ASSERT_EQ_FLT(d[1], 8.0F, 0.0F, "slarts quick return d1");
        ASSERT_EQ_FLT(e[0], 9.0F, 0.0F, "slarts quick return e0");
        ASSERT_EQ_FLT(e[1], 10.0F, 0.0F, "slarts quick return e1");
    }
}

int main(void) {
    srand(42);
    test_slarts_basic();
    print_test_summary("slarts_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
