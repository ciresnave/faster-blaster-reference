/* Test for sgetfb_ - smoke test */
#include "../test_common.h"
#include <blas_reference.h>
#include <stdio.h>
#include <stdlib.h>

static void test_sgetfb_basic(void) {
    TEST_SUITE("sgetfb_ basic");

    TEST_CASE("nonpositive sizes or blocksize return success without modifying buffers");
    {
        int m = -1;
        int n = 2;
        int nb = 1;
        float a[1] = {5.0F};
        int lda = 0;
        int ipiv[1] = {7};
        int info = -1;

        sgetfb_(&m, &n, &nb, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(0, info, "sgetfb_ negative m quick return info");
        ASSERT_EQ_FLT(5.0F, a[0], 0.0F, "sgetfb_ negative m preserves a");
        ASSERT_EQ_INT(7, ipiv[0], "sgetfb_ negative m preserves ipiv");

        m = 2;
        n = 0;
        info = -1;
        sgetfb_(&m, &n, &nb, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(0, info, "sgetfb_ zero n quick return info");

        n = 2;
        nb = 0;
        info = -1;
        sgetfb_(&m, &n, &nb, a, &lda, ipiv, &info);
        ASSERT_EQ_INT(0, info, "sgetfb_ zero nb quick return info");
    }

    TEST_CASE("single-block path matches sgetrf when nb covers all pivots");
    {
        int m = 2;
        int n = 2;
        int nb = 2;
        float a_getfb[4] = {0.0F, 2.0F, 1.0F, 3.0F};
        float a_getrf[4] = {0.0F, 2.0F, 1.0F, 3.0F};
        int lda = 2;
        int ipiv_getfb[2] = {0, 0};
        int ipiv_getrf[2] = {0, 0};
        int info_getfb = -1;
        int info_getrf = -1;

        sgetfb_(&m, &n, &nb, a_getfb, &lda, ipiv_getfb, &info_getfb);
        sgetrf_(&m, &n, a_getrf, &lda, ipiv_getrf, &info_getrf);

        ASSERT_EQ_INT(info_getrf, info_getfb, "sgetfb_ matches sgetrf info");
        ASSERT_EQ_FLT(a_getrf[0], a_getfb[0], 1e-6F, "sgetfb_ matches sgetrf a[0]");
        ASSERT_EQ_FLT(a_getrf[1], a_getfb[1], 1e-6F, "sgetfb_ matches sgetrf a[1]");
        ASSERT_EQ_FLT(a_getrf[2], a_getfb[2], 1e-6F, "sgetfb_ matches sgetrf a[2]");
        ASSERT_EQ_FLT(a_getrf[3], a_getfb[3], 1e-6F, "sgetfb_ matches sgetrf a[3]");
        ASSERT_EQ_INT(ipiv_getrf[0], ipiv_getfb[0], "sgetfb_ matches sgetrf ipiv[0]");
        ASSERT_EQ_INT(ipiv_getrf[1], ipiv_getfb[1], "sgetfb_ matches sgetrf ipiv[1]");
    }
}

int main(void) {
    srand(42);
    test_sgetfb_basic();
    print_test_summary("sgetfb_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
