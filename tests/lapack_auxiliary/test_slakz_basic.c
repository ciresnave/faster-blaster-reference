/* Tests for slakz_ */
#include "../test_common.h"
#include <stdlib.h>

extern void slakz_(int *n, float *d, float *e, int *k, float *z, float *w, float *lambd, float *lam);

static void test_slakz_basic(void) {
    TEST_SUITE("slakz_ basic");

    TEST_CASE("n less than one returns zero eigenvalue bound");
    {
        int n = 0;
        int k = 1;
        float d[1] = {7.0F};
        float e[1] = {8.0F};
        float z[1] = {9.0F};
        float w[1] = {10.0F};
        float lambd = -2.0F;
        float lam = 5.0F;

        slakz_(&n, d, e, &k, z, w, &lambd, &lam);

        ASSERT_EQ_FLT(lam, 0.0F, 0.0F, "slakz n<1 lam");
    }

    TEST_CASE("valid input returns d[k-1] plus lambd");
    {
        int n = 3;
        int k = 2;
        float d[3] = {1.0F, 5.0F, 9.0F};
        float e[2] = {100.0F, 200.0F};
        float z[3] = {300.0F, 400.0F, 500.0F};
        float w[3] = {600.0F, 700.0F, 800.0F};
        float lambd = -0.25F;
        float lam = 0.0F;

        slakz_(&n, d, e, &k, z, w, &lambd, &lam);

        ASSERT_EQ_FLT(lam, 4.75F, 0.0F, "slakz shift update");
    }
}

int main(void) {
    srand(42);
    test_slakz_basic();
    print_test_summary("slakz_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
