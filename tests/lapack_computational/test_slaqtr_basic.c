/* Deterministic tests for slaqtr_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_slaqtr_basic(void) {
    TEST_SUITE("slaqtr_ basic");

    TEST_CASE("n=0 quick-return preserves scale");
    {
        int ltran = 0;
        int lreal = 1;
        int n = 0;
        int ldt = 1;
        int info = -1;
        float t[1] = {0.0F};
        float b[1] = {0.0F};
        float w = 0.0F;
        float scale = -1.0F;
        float x[1] = {7.0F};
        float work[1] = {5.0F};

        slaqtr_(&ltran, &lreal, &n, t, &ldt, b, &w, &scale, x, work, &info);

        ASSERT_EQ_INT(info, 0, "slaqtr_ accepts n=0");
        ASSERT_EQ_FLT(scale, 1.0F, 1.0e-6F, "slaqtr_ resets scale on quick return");
        ASSERT_EQ_FLT(x[0], 7.0F, 1.0e-6F, "slaqtr_ leaves x unchanged on quick return");
    }

    TEST_CASE("Solves real 2x2 quasi-triangular system");
    {
        int ltran = 0;
        int lreal = 1;
        int n = 2;
        int ldt = 2;
        int info = -1;
        float t[4] = {2.0F, -3.0F, 1.0F, 4.0F};
        float b[2] = {0.0F, 0.0F};
        float w = 0.0F;
        float scale = 0.0F;
        float x[4] = {1.0F, -7.0F, 99.0F, 99.0F};
        float work[2] = {0.0F, 0.0F};

        slaqtr_(&ltran, &lreal, &n, t, &ldt, b, &w, &scale, x, work, &info);

        ASSERT_EQ_INT(info, 0, "slaqtr_ solves real notranspose case");
        ASSERT_EQ_FLT(scale, 1.0F, 1.0e-6F, "slaqtr_ keeps scale at one for well-conditioned system");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0e-5F, "slaqtr_ recovers first real solution entry");
        ASSERT_EQ_FLT(x[1], -1.0F, 1.0e-5F, "slaqtr_ recovers second real solution entry");
    }

    TEST_CASE("Solves transposed real 2x2 system");
    {
        int ltran = 1;
        int lreal = 1;
        int n = 2;
        int ldt = 2;
        int info = -1;
        float t[4] = {2.0F, -3.0F, 1.0F, 4.0F};
        float b[2] = {0.0F, 0.0F};
        float w = 0.0F;
        float scale = 0.0F;
        float x[4] = {5.0F, -3.0F, 88.0F, 77.0F};
        float work[2] = {0.0F, 0.0F};

        slaqtr_(&ltran, &lreal, &n, t, &ldt, b, &w, &scale, x, work, &info);

        ASSERT_EQ_INT(info, 0, "slaqtr_ solves real transpose case");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0e-5F, "slaqtr_ recovers first transpose solution entry");
        ASSERT_EQ_FLT(x[1], -1.0F, 1.0e-5F, "slaqtr_ recovers second transpose solution entry");
    }

    TEST_CASE("Solves special complex system in real arithmetic");
    {
        int ltran = 0;
        int lreal = 0;
        int n = 1;
        int ldt = 1;
        int info = -1;
        float t[1] = {2.0F};
        float b[1] = {3.0F};
        float w = 0.0F;
        float scale = 0.0F;
        float x[2] = {5.0F, 1.0F};
        float work[1] = {0.0F};

        slaqtr_(&ltran, &lreal, &n, t, &ldt, b, &w, &scale, x, work, &info);

        ASSERT_EQ_INT(info, 0, "slaqtr_ solves special complex system");
        ASSERT_EQ_FLT(scale, 1.0F, 1.0e-6F, "slaqtr_ keeps scale at one for complex 1x1 case");
        ASSERT_EQ_FLT(x[0], 1.0F, 1.0e-5F, "slaqtr_ recovers real part of the solution");
        ASSERT_EQ_FLT(x[1], -1.0F, 1.0e-5F, "slaqtr_ recovers imaginary part of the solution");
    }
}

int main(void) {
    srand(42);
    test_slaqtr_basic();
    print_test_summary("slaqtr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
