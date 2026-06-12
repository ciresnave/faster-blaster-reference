/* Test for dgeqrt_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_dgeqrt_basic(void) {
    TEST_SUITE("dgeqrt_ basic");

    TEST_CASE("nonpositive sizes or blocksize return success without modifying buffers");
    {
        int m = -1;
        int n = 2;
        int nb = 1;
        double a[1] = {5.0};
        int lda = 0;
        double t[1] = {6.0};
        int ldt = 0;
        double work[1] = {7.0};
        int info = -1;

        dgeqrt_(&m, &n, &nb, a, &lda, t, &ldt, work, &info);
        ASSERT_EQ_INT(0, info, "dgeqrt_ negative m quick return info");
        ASSERT_EQ_DBL(5.0, a[0], 0.0, "dgeqrt_ negative m preserves a");
        ASSERT_EQ_DBL(6.0, t[0], 0.0, "dgeqrt_ negative m preserves t");
        ASSERT_EQ_DBL(7.0, work[0], 0.0, "dgeqrt_ negative m preserves work");

        m = 2;
        n = 0;
        info = -1;
        dgeqrt_(&m, &n, &nb, a, &lda, t, &ldt, work, &info);
        ASSERT_EQ_INT(0, info, "dgeqrt_ zero n quick return info");

        n = 2;
        nb = 0;
        info = -1;
        dgeqrt_(&m, &n, &nb, a, &lda, t, &ldt, work, &info);
        ASSERT_EQ_INT(0, info, "dgeqrt_ zero nb quick return info");
    }

    TEST_CASE("positive sizes match the delegated dgeqrf path and leave T untouched");
    {
        int m = 2;
        int n = 2;
        int nb = 1;
        double a_geqrt[4] = {1.0, 3.0, 2.0, 4.0};
        double a_geqrf[4] = {1.0, 3.0, 2.0, 4.0};
        int lda = 2;
        double t[4] = {9.0, 8.0, 7.0, 6.0};
        int ldt = 2;
        double work_geqrt[4] = {0.0, 0.0, 5.0, 6.0};
        double tau_geqrf[2] = {0.0, 0.0};
        double work_geqrf[2] = {5.0, 6.0};
        int geqrf_lwork = 2;
        int info_geqrt = -1;
        int info_geqrf = -1;

        dgeqrt_(&m, &n, &nb, a_geqrt, &lda, t, &ldt, work_geqrt, &info_geqrt);
        dgeqrf_(&m, &n, a_geqrf, &lda, tau_geqrf, work_geqrf, &geqrf_lwork, &info_geqrf);

        ASSERT_EQ_INT(info_geqrf, info_geqrt, "dgeqrt_ matches dgeqrf info");
        ASSERT_EQ_DBL(a_geqrf[0], a_geqrt[0], 1e-12, "dgeqrt_ matches dgeqrf a[0]");
        ASSERT_EQ_DBL(a_geqrf[1], a_geqrt[1], 1e-12, "dgeqrt_ matches dgeqrf a[1]");
        ASSERT_EQ_DBL(a_geqrf[2], a_geqrt[2], 1e-12, "dgeqrt_ matches dgeqrf a[2]");
        ASSERT_EQ_DBL(a_geqrf[3], a_geqrt[3], 1e-12, "dgeqrt_ matches dgeqrf a[3]");
        ASSERT_EQ_DBL(tau_geqrf[0], work_geqrt[0], 1e-12, "dgeqrt_ stores tau[0] in work");
        ASSERT_EQ_DBL(tau_geqrf[1], work_geqrt[1], 1e-12, "dgeqrt_ stores tau[1] in work");
        ASSERT_EQ_DBL(9.0, t[0], 0.0, "dgeqrt_ preserves T[0]");
        ASSERT_EQ_DBL(8.0, t[1], 0.0, "dgeqrt_ preserves T[1]");
        ASSERT_EQ_DBL(7.0, t[2], 0.0, "dgeqrt_ preserves T[2]");
        ASSERT_EQ_DBL(6.0, t[3], 0.0, "dgeqrt_ preserves T[3]");
    }
}

int main(void) {
    srand(42);
    test_dgeqrt_basic();
    print_test_summary("dgeqrt_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
