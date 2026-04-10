#include "../test_common.h"
extern void clagtm_(char *trans, int *n, int *nrhs, float *alpha, float _Complex *dl, float _Complex *d,
                    float _Complex *du, float _Complex *x, int *ldx, float *beta, float _Complex *b, int *ldb);

static void test_clagtm_quick_return(void) {
    TEST_CASE("Quick return leaves data untouched when n is zero");
    {
        char trans = 'N';
        int n = 0;
        int nrhs = 1;
        int ldx = 1;
        int ldb = 1;
        float alpha = 1.0F;
        float beta = 0.0F;
        float _Complex x[1] = {5.0F + (1.0F * _Complex_I)};
        float _Complex b[1] = {7.0F + (2.0F * _Complex_I)};

        clagtm_(&trans, &n, &nrhs, &alpha, NULL, NULL, NULL, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), 7.0F, 1.0e-5F, "clagtm quick return real");
        ASSERT_EQ_FLT(cimagf(b[0]), 2.0F, 1.0e-5F, "clagtm quick return imag");
    }
}

static void test_clagtm_no_transpose_with_zero_beta(void) {
    TEST_CASE("No-transpose path multiplies a complex tridiagonal matrix correctly");
    {
        char trans = 'N';
        int n = 2;
        int nrhs = 1;
        int ldx = 2;
        int ldb = 2;
        float alpha = 1.0F;
        float beta = 0.0F;
        float _Complex dl[1] = {5.0F - (1.0F * _Complex_I)};
        float _Complex d[2] = {1.0F + (2.0F * _Complex_I), -2.0F + (3.0F * _Complex_I)};
        float _Complex du[1] = {3.0F + (4.0F * _Complex_I)};
        float _Complex x[2] = {2.0F - (1.0F * _Complex_I), 1.0F + (2.0F * _Complex_I)};
        float _Complex b[2] = {9.0F + (9.0F * _Complex_I), 8.0F + (8.0F * _Complex_I)};

        clagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), -1.0F, 1.0e-5F, "clagtm n row0 real");
        ASSERT_EQ_FLT(cimagf(b[0]), 13.0F, 1.0e-5F, "clagtm n row0 imag");
        ASSERT_EQ_FLT(crealf(b[1]), 1.0F, 1.0e-5F, "clagtm n row1 real");
        ASSERT_EQ_FLT(cimagf(b[1]), -8.0F, 1.0e-5F, "clagtm n row1 imag");
    }
}

static void test_clagtm_conjugate_transpose_with_negative_beta(void) {
    TEST_CASE("Conjugate-transpose path applies conjugation and beta equals minus one");
    {
        char trans = 'C';
        int n = 2;
        int nrhs = 1;
        int ldx = 2;
        int ldb = 2;
        float alpha = 1.0F;
        float beta = -1.0F;
        float _Complex dl[1] = {5.0F - (1.0F * _Complex_I)};
        float _Complex d[2] = {1.0F + (2.0F * _Complex_I), -2.0F + (3.0F * _Complex_I)};
        float _Complex du[1] = {3.0F + (4.0F * _Complex_I)};
        float _Complex x[2] = {2.0F - (1.0F * _Complex_I), 1.0F + (2.0F * _Complex_I)};
        float _Complex b[2] = {1.0F + (1.0F * _Complex_I), 2.0F - (2.0F * _Complex_I)};

        clagtm_(&trans, &n, &nrhs, &alpha, dl, d, du, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), 2.0F, 1.0e-5F, "clagtm c row0 real");
        ASSERT_EQ_FLT(cimagf(b[0]), 5.0F, 1.0e-5F, "clagtm c row0 imag");
        ASSERT_EQ_FLT(crealf(b[1]), 4.0F, 1.0e-5F, "clagtm c row1 real");
        ASSERT_EQ_FLT(cimagf(b[1]), -16.0F, 1.0e-5F, "clagtm c row1 imag");
    }
}

static void test_clagtm_invalid_scalars_fall_back_to_documented_defaults(void) {
    TEST_CASE("Invalid alpha and beta values behave like alpha equals zero and beta equals one");
    {
        char trans = 'N';
        int n = 1;
        int nrhs = 1;
        int ldx = 1;
        int ldb = 1;
        float alpha = 2.0F;
        float beta = 2.0F;
        float _Complex d[1] = {7.0F + (3.0F * _Complex_I)};
        float _Complex x[1] = {3.0F - (1.0F * _Complex_I)};
        float _Complex b[1] = {11.0F + (4.0F * _Complex_I)};

        clagtm_(&trans, &n, &nrhs, &alpha, NULL, d, NULL, x, &ldx, &beta, b, &ldb);

        ASSERT_EQ_FLT(crealf(b[0]), 11.0F, 1.0e-5F, "clagtm invalid real");
        ASSERT_EQ_FLT(cimagf(b[0]), 4.0F, 1.0e-5F, "clagtm invalid imag");
    }
}

int main(void) {
    srand(42);
    TEST_SUITE("clagtm_ basic");
    test_clagtm_quick_return();
    test_clagtm_no_transpose_with_zero_beta();
    test_clagtm_conjugate_transpose_with_negative_beta();
    test_clagtm_invalid_scalars_fall_back_to_documented_defaults();
    print_test_summary("clagtm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
