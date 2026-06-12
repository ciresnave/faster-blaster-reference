/* Test for slaqr1_ */
#include "../test_common.h"

extern void slaqr1_(int *n, float *h, int *ldh, float *sr1, float *si1, float *sr2, float *si2, float *v);

static void test_slaqr1_basic(void) {
    TEST_SUITE("slaqr1_ basic");

    TEST_CASE("2x2 double-shift start vector matches the LAPACK formula");
    {
        int n = 2;
        int ldh = 2;
        float h[4] = {4.0f, 1.0f, 2.0f, 3.0f};
        float sr1 = 1.0f;
        float si1 = 0.0f;
        float sr2 = 2.0f;
        float si2 = 0.0f;
        float v[3] = {0.0f, 0.0f, 0.0f};

        slaqr1_(&n, h, &ldh, &sr1, &si1, &sr2, &si2, v);

        ASSERT_EQ_FLT(v[0], 8.0f / 3.0f, 1.0e-6f, "slaqr1 2x2 v0");
        ASSERT_EQ_FLT(v[1], 4.0f / 3.0f, 1.0e-6f, "slaqr1 2x2 v1");
        ASSERT_EQ_FLT(v[2], 0.0f, 1.0e-6f, "slaqr1 2x2 v2");
    }

    TEST_CASE("3x3 double-shift start vector matches the LAPACK formula");
    {
        int n = 3;
        int ldh = 3;
        float h[9] = {4.0f, 1.0f, 0.0f, 5.0f, 3.0f, 2.0f, 6.0f, 7.0f, 8.0f};
        float sr1 = 1.0f;
        float si1 = 0.0f;
        float sr2 = 2.0f;
        float si2 = 0.0f;
        float v[3] = {0.0f, 0.0f, 0.0f};

        slaqr1_(&n, h, &ldh, &sr1, &si1, &sr2, &si2, v);

        ASSERT_EQ_FLT(v[0], 11.0f / 3.0f, 1.0e-6f, "slaqr1 3x3 v0");
        ASSERT_EQ_FLT(v[1], 4.0f / 3.0f, 1.0e-6f, "slaqr1 3x3 v1");
        ASSERT_EQ_FLT(v[2], 7.0f / 3.0f, 1.0e-6f, "slaqr1 3x3 v2");
    }

    TEST_CASE("3x3 start vector handles nonzero imaginary shifts and the h31 path");
    {
        int n = 3;
        int ldh = 3;
        float h[9] = {3.0F, 2.0F, -1.0F, 5.0F, -4.0F, 6.0F, 7.0F, -8.0F, 9.0F};
        float sr1 = 1.0F;
        float si1 = 2.0F;
        float sr2 = -2.0F;
        float si2 = -3.0F;
        float v[3] = {0.0F, 0.0F, 0.0F};

        slaqr1_(&n, h, &ldh, &sr1, &si1, &sr2, &si2, v);

        ASSERT_EQ_FLT(v[0], 19.0F / 11.0F, 1.0e-6F, "slaqr1 complex shifts v0");
        ASSERT_EQ_FLT(v[1], -6.0F / 11.0F, 1.0e-6F, "slaqr1 complex shifts v1");
        ASSERT_EQ_FLT(v[2], -29.0F / 11.0F, 1.0e-6F, "slaqr1 complex shifts v2");
    }

    TEST_CASE("Exact zero scale returns the zero vector");
    {
        int n = 3;
        int ldh = 3;
        float h[9] = {2.0F, 0.0F, 0.0F, 5.0F, 4.0F, 6.0F, 7.0F, 8.0F, 9.0F};
        float sr1 = -1.0F;
        float si1 = 4.0F;
        float sr2 = 2.0F;
        float si2 = 0.0F;
        float v[3] = {13.0F, -14.0F, 15.0F};

        slaqr1_(&n, h, &ldh, &sr1, &si1, &sr2, &si2, v);

        ASSERT_EQ_FLT(v[0], 0.0F, 1.0e-6F, "slaqr1 zero scale v0");
        ASSERT_EQ_FLT(v[1], 0.0F, 1.0e-6F, "slaqr1 zero scale v1");
        ASSERT_EQ_FLT(v[2], 0.0F, 1.0e-6F, "slaqr1 zero scale v2");
    }
}

int main(void) {
    srand(42);
    test_slaqr1_basic();
    print_test_summary("slaqr1_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
