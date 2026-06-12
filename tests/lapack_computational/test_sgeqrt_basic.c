/* Test for sgeqrt_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_sgeqrt_basic(void) {
    TEST_SUITE("sgeqrt_ basic");

    TEST_CASE("nonpositive sizes or blocksize return success without modifying buffers");
    {
        int m = -1;
        int n = 2;
        int nb = 1;
        float a[1] = {5.0F};
        int lda = 0;
        float t[1] = {6.0F};
        int ldt = 0;
        float work[1] = {7.0F};
        int info = -1;

        sgeqrt_(&m, &n, &nb, a, &lda, t, &ldt, work, &info);
        ASSERT_EQ_INT(0, info, "sgeqrt_ negative m quick return info");
        ASSERT_EQ_FLT(5.0F, a[0], 0.0F, "sgeqrt_ negative m preserves a");
        ASSERT_EQ_FLT(6.0F, t[0], 0.0F, "sgeqrt_ negative m preserves t");
        ASSERT_EQ_FLT(7.0F, work[0], 0.0F, "sgeqrt_ negative m preserves work");

        m = 2;
        n = 0;
        info = -1;
        sgeqrt_(&m, &n, &nb, a, &lda, t, &ldt, work, &info);
        ASSERT_EQ_INT(0, info, "sgeqrt_ zero n quick return info");

        n = 2;
        nb = 0;
        info = -1;
        sgeqrt_(&m, &n, &nb, a, &lda, t, &ldt, work, &info);
        ASSERT_EQ_INT(0, info, "sgeqrt_ zero nb quick return info");
    }

    TEST_CASE("positive sizes match the delegated sgeqrf path and leave T untouched");
    {
        int m = 2;
        int n = 2;
        int nb = 1;
        float a_geqrt[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        float a_geqrf[4] = {1.0F, 3.0F, 2.0F, 4.0F};
        int lda = 2;
        float t[4] = {9.0F, 8.0F, 7.0F, 6.0F};
        int ldt = 2;
        float work_geqrt[4] = {0.0F, 0.0F, 5.0F, 6.0F};
        float tau_geqrf[2] = {0.0F, 0.0F};
        float work_geqrf[2] = {5.0F, 6.0F};
        int geqrf_lwork = 2;
        int info_geqrt = -1;
        int info_geqrf = -1;

        sgeqrt_(&m, &n, &nb, a_geqrt, &lda, t, &ldt, work_geqrt, &info_geqrt);
        sgeqrf_(&m, &n, a_geqrf, &lda, tau_geqrf, work_geqrf, &geqrf_lwork, &info_geqrf);

        ASSERT_EQ_INT(info_geqrf, info_geqrt, "sgeqrt_ matches sgeqrf info");
        ASSERT_EQ_FLT(a_geqrf[0], a_geqrt[0], 1e-6F, "sgeqrt_ matches sgeqrf a[0]");
        ASSERT_EQ_FLT(a_geqrf[1], a_geqrt[1], 1e-6F, "sgeqrt_ matches sgeqrf a[1]");
        ASSERT_EQ_FLT(a_geqrf[2], a_geqrt[2], 1e-6F, "sgeqrt_ matches sgeqrf a[2]");
        ASSERT_EQ_FLT(a_geqrf[3], a_geqrt[3], 1e-6F, "sgeqrt_ matches sgeqrf a[3]");
        ASSERT_EQ_FLT(tau_geqrf[0], work_geqrt[0], 1e-6F, "sgeqrt_ stores tau[0] in work");
        ASSERT_EQ_FLT(tau_geqrf[1], work_geqrt[1], 1e-6F, "sgeqrt_ stores tau[1] in work");
        ASSERT_EQ_FLT(9.0F, t[0], 0.0F, "sgeqrt_ preserves T[0]");
        ASSERT_EQ_FLT(8.0F, t[1], 0.0F, "sgeqrt_ preserves T[1]");
        ASSERT_EQ_FLT(7.0F, t[2], 0.0F, "sgeqrt_ preserves T[2]");
        ASSERT_EQ_FLT(6.0F, t[3], 0.0F, "sgeqrt_ preserves T[3]");
    }
}

int main(void) {
    srand(42);
    test_sgeqrt_basic();
    print_test_summary("sgeqrt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
