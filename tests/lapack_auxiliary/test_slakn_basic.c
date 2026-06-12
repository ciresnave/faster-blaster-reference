/* Tests for slakn_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slakn_(int *n, float *d, float *e, float *e2, float *kn);

static void test_slakn_basic(void) {
    TEST_SUITE("slakn_ basic");

    TEST_CASE("n less than one returns zero");
    {
        int n = 0;
        float d[1] = {7.0f};
        float e[1] = {5.0f};
        float e2[1] = {3.0f};
        float kn = -1.0f;

        slakn_(&n, d, e, e2, &kn);

        ASSERT_EQ_FLT(kn, 0.0f, 0.0f, "slakn n<1 kn");
    }

    TEST_CASE("returns the maximum absolute value across d and e");
    {
        int n = 4;
        float d[4] = {-1.5f, 2.25f, -0.5f, 1.0f};
        float e[3] = {-3.5f, 0.25f, -2.0f};
        float e2[3] = {9.0f, 16.0f, 25.0f};
        float kn = 0.0f;

        slakn_(&n, d, e, e2, &kn);

        ASSERT_EQ_FLT(kn, 3.5f, 0.0f, "slakn max abs over d and e");
    }

    TEST_CASE("all-zero inputs fall back to one");
    {
        int n = 3;
        float d[3] = {0.0f, 0.0f, 0.0f};
        float e[2] = {0.0f, 0.0f};
        float e2[2] = {4.0f, 9.0f};
        float kn = 0.0f;

        slakn_(&n, d, e, e2, &kn);

        ASSERT_EQ_FLT(kn, 1.0f, 0.0f, "slakn zero fallback");
    }

    TEST_CASE("n equals one ignores off-diagonal storage");
    {
        int n = 1;
        float d[1] = {-2.0f};
        float e[1] = {99.0f};
        float e2[1] = {123.0f};
        float kn = 0.0f;

        slakn_(&n, d, e, e2, &kn);

        ASSERT_EQ_FLT(kn, 2.0f, 0.0f, "slakn n=1 ignores e");
    }
}

int main(void) {
    srand(42);
    test_slakn_basic();
    print_test_summary("slakn_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
