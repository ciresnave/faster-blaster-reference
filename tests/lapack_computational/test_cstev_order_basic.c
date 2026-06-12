/* Deterministic tests for cstev_order_. */
#include "../test_common.h"
#include <blas_reference.h>

#include <math.h>

static void test_cstev_order_basic(void) {
    TEST_SUITE("cstev_order_ basic");

    TEST_CASE("Rejects invalid job selector");
    {
        char jobz = 'X';
        int n = 0;
        int ldz = 1;
        int info = 0;

        cstev_order_(&jobz, &n, NULL, NULL, NULL, &ldz, NULL, &info);
        ASSERT_EQ_INT(info, -1, "cstev_order_ rejects unsupported job selector");
    }

    TEST_CASE("Sorts diagonal eigenvalues without vectors");
    {
        char jobz = 'N';
        int n = 2;
        int ldz = 1;
        int info = -1;
        float d[2] = {3.0F, 1.0F};
        float e[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float _Complex z_dummy[1] = {0.0F};

        cstev_order_(&jobz, &n, d, e, z_dummy, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "cstev_order_ accepts diagonal spectrum without vectors");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0E-6F, "cstev_order_ sorts the lower eigenvalue first");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-6F, "cstev_order_ sorts the higher eigenvalue last");
    }

    TEST_CASE("Sorts diagonal eigenvectors with eigenvalues");
    {
        char jobz = 'V';
        int n = 2;
        int ldz = 2;
        int info = -1;
        float d[2] = {3.0F, 1.0F};
        float e[1] = {0.0F};
        float work[4] = {0.0F, 0.0F, 0.0F, 0.0F};
        float _Complex z[4] = {0.0F, 0.0F, 0.0F, 0.0F};

        cstev_order_(&jobz, &n, d, e, z, &ldz, work, &info);
        ASSERT_EQ_INT(info, 0, "cstev_order_ computes ordered eigenvectors");
        ASSERT_EQ_FLT(d[0], 1.0F, 1.0E-6F, "cstev_order_ keeps eigenvalues ordered when vectors are requested");
        ASSERT_EQ_FLT(d[1], 3.0F, 1.0E-6F, "cstev_order_ keeps eigenvalues ordered when vectors are requested");
        ASSERT_EQ_FLT(crealf(z[0]), 0.0F, 1.0E-6F, "cstev_order_ zeroes the first-row entry of the first vector");
        ASSERT_EQ_FLT(cimagf(z[0]), 0.0F, 1.0E-6F, "cstev_order_ keeps the first vector real in the first row");
        ASSERT_TRUE(fabsf(fabsf(crealf(z[1])) - 1.0F) <= 1.0E-6F,
                    "cstev_order_ places the first eigenvector on row two");
        ASSERT_EQ_FLT(cimagf(z[1]), 0.0F, 1.0E-6F, "cstev_order_ keeps the first eigenvector imaginary part zero");
        ASSERT_TRUE(fabsf(fabsf(crealf(z[2])) - 1.0F) <= 1.0E-6F,
                    "cstev_order_ places the second eigenvector on row one");
        ASSERT_EQ_FLT(cimagf(z[2]), 0.0F, 1.0E-6F, "cstev_order_ keeps the second eigenvector imaginary part zero");
        ASSERT_EQ_FLT(crealf(z[3]), 0.0F, 1.0E-6F, "cstev_order_ zeroes the second-row entry of the second vector");
        ASSERT_EQ_FLT(cimagf(z[3]), 0.0F, 1.0E-6F, "cstev_order_ keeps the second vector real in the second row");
    }
}

int main(void) {
    test_cstev_order_basic();
    print_test_summary("cstev_order_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
