#include "../test_common.h"

extern void claein_(int *rightv, int *noinit, int *n, float _Complex *h, int *ldh, float _Complex *w, float _Complex *v,
                    float _Complex *b, int *ldb, float *rwork, float *eps3, float *smlnum, int *info);

static float residual_norm_2x2_complex_float(const float _Complex *h, int ldh, float _Complex w,
                                             const float _Complex *v) {
    float _Complex r0 = (h[0] * v[0] + h[ldh] * v[1]) - (w * v[0]);
    float _Complex r1 = (h[1] * v[0] + h[ldh + 1] * v[1]) - (w * v[1]);
    return cabsf(r0) + cabsf(r1);
}

static void test_claein_basic(void) {
    TEST_SUITE("claein_ basic");

    TEST_CASE("Rejects negative order and undersized leading dimensions");
    {
        int rightv = 1;
        int noinit = 1;
        int n = -1;
        int ldh = 1;
        int ldb = 1;
        int info = 0;
        float _Complex h[1] = {0.0F + (0.0F * _Complex_I)};
        float _Complex w = 0.0F + (0.0F * _Complex_I);
        float _Complex v[1] = {9.0F + (1.0F * _Complex_I)};
        float _Complex b[1] = {7.0F + (0.0F * _Complex_I)};
        float rwork[1] = {6.0F};
        float eps3 = 1.0E-6F;
        float smlnum = 1.0E-30F;

        claein_(&rightv, &noinit, &n, h, &ldh, &w, v, b, &ldb, rwork, &eps3, &smlnum, &info);

        ASSERT_EQ_INT(-3, info, "claein_ reports invalid n");
        ASSERT_TRUE(cabsf(v[0] - (9.0F + (1.0F * _Complex_I))) == 0.0F, "claein_ leaves v unchanged on invalid n");

        n = 2;
        ldh = 1;
        ldb = 2;
        info = 0;
        float _Complex h2[4] = {2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                                5.0F + (2.0F * _Complex_I)};
        float _Complex v2[2] = {1.0F + (0.0F * _Complex_I), 2.0F + (0.0F * _Complex_I)};
        float _Complex b2[4] = {0};
        float rwork2[2] = {0.0F, 0.0F};
        claein_(&rightv, &noinit, &n, h2, &ldh, &w, v2, b2, &ldb, rwork2, &eps3, &smlnum, &info);
        ASSERT_EQ_INT(-5, info, "claein_ reports invalid ldh");

        ldh = 2;
        ldb = 1;
        info = 0;
        claein_(&rightv, &noinit, &n, h2, &ldh, &w, v2, b2, &ldb, rwork2, &eps3, &smlnum, &info);
        ASSERT_EQ_INT(-9, info, "claein_ reports invalid ldb");
    }

    TEST_CASE("1x1 complex inverse iteration eigenvector");
    {
        int rightv = 1;
        int noinit = 0;
        int n = 1;
        int ldh = 1;
        int ldb = 1;
        int info = -1;
        float _Complex h[1] = {2.0F + (0.0F * _Complex_I)};
        float _Complex w = 2.1F + (0.0F * _Complex_I);
        float _Complex v[1] = {1.0F + (0.0F * _Complex_I)};
        float _Complex b[1] = {0.0F + (0.0F * _Complex_I)};
        float rwork[1] = {0.0F};
        float eps3 = 1.0E-6F;
        float smlnum = 1.0E-30F;

        claein_(&rightv, &noinit, &n, h, &ldh, &w, v, b, &ldb, rwork, &eps3, &smlnum, &info);

        ASSERT_EQ_INT(0, info, "claein info");
        ASSERT_TRUE(cabsf(v[0]) > 0.0F, "nonzero eigenvector");
    }

    TEST_CASE("Finds the eigenvector for the second diagonal entry of a 2x2 matrix");
    {
        int rightv = 1;
        int noinit = 1;
        int n = 2;
        int ldh = 2;
        int ldb = 2;
        int info = -1;
        float _Complex h[4] = {2.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I),
                               5.0F + (2.0F * _Complex_I)};
        float _Complex w = 5.0F + (2.0F * _Complex_I);
        float _Complex v[2] = {0.0F + (0.0F * _Complex_I), 0.0F + (0.0F * _Complex_I)};
        float _Complex b[4] = {11.0F + (0.0F * _Complex_I), 12.0F + (0.0F * _Complex_I), 13.0F + (0.0F * _Complex_I),
                               14.0F + (0.0F * _Complex_I)};
        float rwork[2] = {21.0F, 22.0F};
        float eps3 = 1.0E-6F;
        float smlnum = 1.0E-30F;

        claein_(&rightv, &noinit, &n, h, &ldh, &w, v, b, &ldb, rwork, &eps3, &smlnum, &info);

        ASSERT_EQ_INT(0, info, "claein_ succeeds for a diagonal 2x2 eigenproblem");
        ASSERT_TRUE(cabsf(v[1]) > 0.5F, "claein_ returns an eigenvector with nonzero second component");
        ASSERT_TRUE(cabsf(v[0]) < 1.0e-4F, "claein_ suppresses the first component for the second eigenvalue");
        ASSERT_EQ_FLT(residual_norm_2x2_complex_float(h, ldh, w, v), 0.0F, 1.0e-4F,
                      "claein_ returns a residual-free eigenvector for a diagonal matrix");
    }
}

int main(void) {
    srand(42);
    test_claein_basic();
    print_test_summary("claein_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
