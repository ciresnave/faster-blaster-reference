/* Deterministic tests for dlaqtr_. */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdlib.h>

static void test_dlaqtr_basic(void) {
    TEST_SUITE("dlaqtr_ basic");

    TEST_CASE("n=0 quick-return preserves scale");
    {
        int ltran = 0;
        int lreal = 1;
        int n = 0;
        int ldt = 1;
        int info = -1;
        double t[1] = {0.0};
        double b[1] = {0.0};
        double w = 0.0;
        double scale = -1.0;
        double x[1] = {7.0};
        double work[1] = {5.0};

        dlaqtr_(&ltran, &lreal, &n, t, &ldt, b, &w, &scale, x, work, &info);

        ASSERT_EQ_INT(info, 0, "dlaqtr_ accepts n=0");
        ASSERT_EQ_DBL(scale, 1.0, 1.0e-12, "dlaqtr_ resets scale on quick return");
        ASSERT_EQ_DBL(x[0], 7.0, 1.0e-12, "dlaqtr_ leaves x unchanged on quick return");
    }

    TEST_CASE("Solves real 2x2 quasi-triangular system");
    {
        int ltran = 0;
        int lreal = 1;
        int n = 2;
        int ldt = 2;
        int info = -1;
        double t[4] = {2.0, -3.0, 1.0, 4.0};
        double b[2] = {0.0, 0.0};
        double w = 0.0;
        double scale = 0.0;
        double x[4] = {1.0, -7.0, 99.0, 99.0};
        double work[2] = {0.0, 0.0};

        dlaqtr_(&ltran, &lreal, &n, t, &ldt, b, &w, &scale, x, work, &info);

        ASSERT_EQ_INT(info, 0, "dlaqtr_ solves real notranspose case");
        ASSERT_EQ_DBL(scale, 1.0, 1.0e-12, "dlaqtr_ keeps scale at one for well-conditioned system");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0e-12, "dlaqtr_ recovers first real solution entry");
        ASSERT_EQ_DBL(x[1], -1.0, 1.0e-12, "dlaqtr_ recovers second real solution entry");
    }

    TEST_CASE("Solves transposed real 2x2 system");
    {
        int ltran = 1;
        int lreal = 1;
        int n = 2;
        int ldt = 2;
        int info = -1;
        double t[4] = {2.0, -3.0, 1.0, 4.0};
        double b[2] = {0.0, 0.0};
        double w = 0.0;
        double scale = 0.0;
        double x[4] = {5.0, -3.0, 88.0, 77.0};
        double work[2] = {0.0, 0.0};

        dlaqtr_(&ltran, &lreal, &n, t, &ldt, b, &w, &scale, x, work, &info);

        ASSERT_EQ_INT(info, 0, "dlaqtr_ solves real transpose case");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0e-12, "dlaqtr_ recovers first transpose solution entry");
        ASSERT_EQ_DBL(x[1], -1.0, 1.0e-12, "dlaqtr_ recovers second transpose solution entry");
    }

    TEST_CASE("Solves special complex system in real arithmetic");
    {
        int ltran = 0;
        int lreal = 0;
        int n = 1;
        int ldt = 1;
        int info = -1;
        double t[1] = {2.0};
        double b[1] = {3.0};
        double w = 0.0;
        double scale = 0.0;
        double x[2] = {5.0, 1.0};
        double work[1] = {0.0};

        dlaqtr_(&ltran, &lreal, &n, t, &ldt, b, &w, &scale, x, work, &info);

        ASSERT_EQ_INT(info, 0, "dlaqtr_ solves special complex system");
        ASSERT_EQ_DBL(scale, 1.0, 1.0e-12, "dlaqtr_ keeps scale at one for complex 1x1 case");
        ASSERT_EQ_DBL(x[0], 1.0, 1.0e-12, "dlaqtr_ recovers real part of the solution");
        ASSERT_EQ_DBL(x[1], -1.0, 1.0e-12, "dlaqtr_ recovers imaginary part of the solution");
    }
}

int main(void) {
    srand(42);
    test_dlaqtr_basic();
    print_test_summary("dlaqtr_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
