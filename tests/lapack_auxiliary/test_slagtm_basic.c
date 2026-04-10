#include "../test_common.h"
extern void slagtm_(char *trans, int *n, int *nrhs, float *alpha, float *dl, float *d, float *du, float *x, int *ldx,
                    float *beta, float *b, int *ldb);

static void test_slagtm_quick_return(void) {
    TEST_CASE("Quick return leaves data untouched when n is zero");
    {
        char trans = 'N';
        int n = 0;
        int nrhs = 1;
        int ldx = 1;
        int ldb = 1;
        float alpha = 1.0F;
        float beta = 0.0F;
        float x[1] = {5.0F};
        float b[1] = {7.0F};

        slagtm_(&trans, &n, &nrhs, &alpha, NULL, NULL, NULL, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(b[0], 7.0F, 1.0e-6F, "slagtm quick return b0");
    }
}

static void test_slagtm_no_transpose_with_zero_beta(void) {
    TEST_CASE("No-transpose path overwrites B when beta is zero and respects leading dimensions");
    {
        char trans = 'N';
        int n = 3;
        int nrhs = 2;
        int ldx = 4;
        int ldb = 4;
        float alpha = 1.0F;
        float beta = 0.0F;
        float dl[2] = {10.0F, 20.0F};
        float d[3] = {1.0F, 2.0F, 3.0F};
        float du[2] = {4.0F, 5.0F};
        float x[8] = {1.0F, 2.0F, 3.0F, 99.0F, 4.0F, 5.0F, 6.0F, 88.0F};
        float b[8] = {111.0F, 112.0F, 113.0F, 777.0F, 121.0F, 122.0F, 123.0F, 888.0F};

        slagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(b[0], 9.0F, 1.0e-6F, "slagtm n col0 row0");
        ASSERT_EQ_FLT(b[1], 29.0F, 1.0e-6F, "slagtm n col0 row1");
        ASSERT_EQ_FLT(b[2], 49.0F, 1.0e-6F, "slagtm n col0 row2");
        ASSERT_EQ_FLT(b[4], 24.0F, 1.0e-6F, "slagtm n col1 row0");
        ASSERT_EQ_FLT(b[5], 80.0F, 1.0e-6F, "slagtm n col1 row1");
        ASSERT_EQ_FLT(b[6], 118.0F, 1.0e-6F, "slagtm n col1 row2");
        ASSERT_EQ_FLT(b[3], 777.0F, 1.0e-6F, "slagtm gap0");
        ASSERT_EQ_FLT(b[7], 888.0F, 1.0e-6F, "slagtm gap1");
    }
}

static void test_slagtm_conjugate_matches_transpose_for_real_data(void) {
    TEST_CASE("Real conjugate-transpose path matches transpose and supports alpha equals minus one");
    {
        char trans = 'C';
        int n = 3;
        int nrhs = 1;
        int ldx = 3;
        int ldb = 3;
        float alpha = -1.0F;
        float beta = 1.0F;
        float dl[2] = {10.0F, 20.0F};
        float d[3] = {1.0F, 2.0F, 3.0F};
        float du[2] = {4.0F, 5.0F};
        float x[3] = {1.0F, 2.0F, 3.0F};
        float b[3] = {1.0F, 2.0F, 3.0F};

        slagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(b[0], -20.0F, 1.0e-6F, "slagtm c row0");
        ASSERT_EQ_FLT(b[1], -66.0F, 1.0e-6F, "slagtm c row1");
        ASSERT_EQ_FLT(b[2], -16.0F, 1.0e-6F, "slagtm c row2");
    }
}

static void test_slagtm_invalid_scalars_fall_back_to_documented_defaults(void) {
    TEST_CASE("Invalid alpha and beta values behave like alpha equals zero and beta equals one");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldx = 1;
        int ldb = 1;
        float alpha = 2.0F;
        float beta = 5.0F;
        float d[1] = {7.0F};
        float x[1] = {3.0F};
        float b[1] = {11.0F};

        slagtm_(&trans, &n, &nrhs, &alpha, NULL, d, NULL, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(b[0], 11.0F, 1.0e-6F, "slagtm invalid scalars b0");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("slagtm_ basic");
    test_slagtm_quick_return();
    test_slagtm_no_transpose_with_zero_beta();
    test_slagtm_conjugate_matches_transpose_for_real_data();
    test_slagtm_invalid_scalars_fall_back_to_documented_defaults();
    print_test_summary("slagtm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
