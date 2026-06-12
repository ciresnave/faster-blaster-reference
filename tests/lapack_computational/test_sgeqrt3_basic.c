/* Test for sgeqrt3_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_sgeqrt3_basic(void) {
    TEST_SUITE("sgeqrt3_ basic");

    TEST_CASE("nonpositive sizes return success without modifying buffers");
    {
        int m = -1;
        int n = 2;
        float a[1] = {5.0F};
        int lda = 0;
        float t[1] = {6.0F};
        int ldt = 0;
        int info = -1;

        sgeqrt3_(&m, &n, a, &lda, t, &ldt, &info);
        ASSERT_EQ_INT(0, info, "sgeqrt3_ negative m quick return info");
        ASSERT_EQ_FLT(5.0F, a[0], 0.0F, "sgeqrt3_ negative m preserves a");
        ASSERT_EQ_FLT(6.0F, t[0], 0.0F, "sgeqrt3_ negative m preserves t");

        m = 2;
        n = 0;
        info = -1;
        sgeqrt3_(&m, &n, a, &lda, t, &ldt, &info);
        ASSERT_EQ_INT(0, info, "sgeqrt3_ zero n quick return info");
    }

    TEST_CASE("positive sizes match the delegated sgeqrf path and preserve T");
    {
        int m = 2;
        int n = 2;
        float a_geqrt3[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float a_geqrf[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        int lda = 2;
        float t[4] = {9.0F, 8.0F, 7.0F, 6.0F};
        int ldt = 2;
        int info_geqrt3 = -1;
        int info_geqrf = -1;
        float tau_geqrf[2] = {0.0F, 0.0F};
        float work_geqrf[2] = {5.0F, 6.0F};
        int lwork = 2;

        sgeqrt3_(&m, &n, a_geqrt3, &lda, t, &ldt, &info_geqrt3);
        sgeqrf_(&m, &n, a_geqrf, &lda, tau_geqrf, work_geqrf, &lwork, &info_geqrf);

        ASSERT_EQ_INT(info_geqrf, info_geqrt3, "sgeqrt3_ matches sgeqrf info");
        ASSERT_EQ_FLT(a_geqrf[0], a_geqrt3[0], 1e-6F, "sgeqrt3_ matches sgeqrf a[0]");
        ASSERT_EQ_FLT(a_geqrf[1], a_geqrt3[1], 1e-6F, "sgeqrt3_ matches sgeqrf a[1]");
        ASSERT_EQ_FLT(a_geqrf[2], a_geqrt3[2], 1e-6F, "sgeqrt3_ matches sgeqrf a[2]");
        ASSERT_EQ_FLT(a_geqrf[3], a_geqrt3[3], 1e-6F, "sgeqrt3_ matches sgeqrf a[3]");
        ASSERT_EQ_FLT(9.0F, t[0], 0.0F, "sgeqrt3_ preserves T[0]");
        ASSERT_EQ_FLT(8.0F, t[1], 0.0F, "sgeqrt3_ preserves T[1]");
        ASSERT_EQ_FLT(7.0F, t[2], 0.0F, "sgeqrt3_ preserves T[2]");
        ASSERT_EQ_FLT(6.0F, t[3], 0.0F, "sgeqrt3_ preserves T[3]");
    }
}

int main(void) {
    srand(42);
    test_sgeqrt3_basic();
    print_test_summary("sgeqrt3_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
