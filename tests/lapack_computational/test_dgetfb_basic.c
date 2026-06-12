/* Test for dgetfb_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_dgetfb_basic(void) {
    TEST_SUITE("dgetfb_ basic");

    TEST_CASE("nonpositive sizes or blocksize return success without modifying buffers");
    {
        int m = -1;
        int n = 2;
        int nb = 1;
        double a[1] = {5.0};
        int lda = 0;
        int ipiv[1] = {7};
        int info = -1;

        dgetfb_(&m, &n, &nb, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(0, info, "dgetfb_ negative m quick return info");
        ASSERT_EQ_DBL(5.0, a[0], 0.0, "dgetfb_ negative m preserves a");
        ASSERT_EQ_INT(7, ipiv[0], "dgetfb_ negative m preserves ipiv");

        m = 2;
        n = 0;
        info = -1;
        dgetfb_(&m, &n, &nb, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(0, info, "dgetfb_ zero n quick return info");

        n = 2;
        nb = 0;
        info = -1;
        dgetfb_(&m, &n, &nb, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(0, info, "dgetfb_ zero nb quick return info");
    }

    TEST_CASE("single-block path matches dgetrf when nb covers all pivots");
    {
        int m = 2;
        int n = 2;
        int nb = 2;
        double a_getfb[4] = {0.0, 2.0, 1.0, 3.0};
        double a_getrf[4] = {0.0, 2.0, 1.0, 3.0};
        int lda = 2;
        int ipiv_getfb[2] = {0, 0};
        int ipiv_getrf[2] = {0, 0};
        int info_getfb = -1;
        int info_getrf = -1;

        dgetfb_(&m, &n, &nb, a_getfb, &lda, ipiv_getfb, &info_getfb);
        dgetrf_(&m, &n, a_getrf, &lda, ipiv_getrf, &info_getrf);

        ASSERT_EQ_INT(info_getrf, info_getfb, "dgetfb_ matches dgetrf info");
        ASSERT_EQ_DBL(a_getrf[0], a_getfb[0], 1e-12, "dgetfb_ matches dgetrf a[0]");
        ASSERT_EQ_DBL(a_getrf[1], a_getfb[1], 1e-12, "dgetfb_ matches dgetrf a[1]");
        ASSERT_EQ_DBL(a_getrf[2], a_getfb[2], 1e-12, "dgetfb_ matches dgetrf a[2]");
        ASSERT_EQ_DBL(a_getrf[3], a_getfb[3], 1e-12, "dgetfb_ matches dgetrf a[3]");
        ASSERT_EQ_INT(ipiv_getrf[0], ipiv_getfb[0], "dgetfb_ matches dgetrf ipiv[0]");
        ASSERT_EQ_INT(ipiv_getrf[1], ipiv_getfb[1], "dgetfb_ matches dgetrf ipiv[1]");
    }
}

int main(void) {
    srand(42);
    test_dgetfb_basic();
    print_test_summary("dgetfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
