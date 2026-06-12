/* Test for dgeqrt3_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_dgeqrt3_basic(void) {
    TEST_SUITE("dgeqrt3_ basic");

    TEST_CASE("nonpositive sizes return success without modifying buffers");
    {
        int m = -1;
        int n = 2;
        double a[1] = {5.0};
        int lda = 0;
        double t[1] = {6.0};
        int ldt = 0;
        int info = -1;

        dgeqrt3_(&m, &n, a, &lda, t, &ldt, &info);
        ASSERT_EQ_INT(0, info, "dgeqrt3_ negative m quick return info");
        ASSERT_EQ_DBL(5.0, a[0], 0.0, "dgeqrt3_ negative m preserves a");
        ASSERT_EQ_DBL(6.0, t[0], 0.0, "dgeqrt3_ negative m preserves t");

        m = 2;
        n = 0;
        info = -1;
        dgeqrt3_(&m, &n, a, &lda, t, &ldt, &info);
        ASSERT_EQ_INT(0, info, "dgeqrt3_ zero n quick return info");
    }

    TEST_CASE("positive sizes match the delegated dgeqrf path and preserve T");
    {
        int m = 2;
        int n = 2;
        double a_geqrt3[4] = {1.0, 3.0, 2.0, 4.0};
        double a_geqrf[4] = {1.0, 3.0, 2.0, 4.0};
        int lda = 2;
        double t[4] = {9.0, 8.0, 7.0, 6.0};
        int ldt = 2;
        int info_geqrt3 = -1;
        int info_geqrf = -1;
        double tau_geqrf[2] = {0.0, 0.0};
        double work_geqrf[2] = {5.0, 6.0};
        int lwork = 2;

        dgeqrt3_(&m, &n, a_geqrt3, &lda, t, &ldt, &info_geqrt3);
        dgeqrf_(&m, &n, a_geqrf, &lda, tau_geqrf, work_geqrf, &lwork, &info_geqrf);

        ASSERT_EQ_INT(info_geqrf, info_geqrt3, "dgeqrt3_ matches dgeqrf info");
        ASSERT_EQ_DBL(a_geqrf[0], a_geqrt3[0], 1e-12, "dgeqrt3_ matches dgeqrf a[0]");
        ASSERT_EQ_DBL(a_geqrf[1], a_geqrt3[1], 1e-12, "dgeqrt3_ matches dgeqrf a[1]");
        ASSERT_EQ_DBL(a_geqrf[2], a_geqrt3[2], 1e-12, "dgeqrt3_ matches dgeqrf a[2]");
        ASSERT_EQ_DBL(a_geqrf[3], a_geqrt3[3], 1e-12, "dgeqrt3_ matches dgeqrf a[3]");
        ASSERT_EQ_DBL(9.0, t[0], 0.0, "dgeqrt3_ preserves T[0]");
        ASSERT_EQ_DBL(8.0, t[1], 0.0, "dgeqrt3_ preserves T[1]");
        ASSERT_EQ_DBL(7.0, t[2], 0.0, "dgeqrt3_ preserves T[2]");
        ASSERT_EQ_DBL(6.0, t[3], 0.0, "dgeqrt3_ preserves T[3]");
    }
}

int main(void) {
    srand(42);
    test_dgeqrt3_basic();
    print_test_summary("dgeqrt3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
