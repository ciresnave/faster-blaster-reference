/* Test for dpbcon_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dpbcon_basic(void) {
    TEST_SUITE("dpbcon_ basic");
    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 1;
        double ab[1] = {NAN};
        int ldab = 1;
        double anorm = 7.0;
        double rcond = INFINITY;
        double work[1] = {-0.0};
        int iwork[1] = {17};
        int info = -123;
        const double expected_ab[1] = {NAN};
        const double expected_work[1] = {-0.0};
        const int expected_iwork[1] = {17};

        dpbcon_(&uplo, &n, &kd, ab, &ldab, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(info, 0, "dpbcon n=0 info");
        ASSERT_EQ_DBL(rcond, INFINITY, 0.0, "dpbcon n=0 leaves rcond");
        ASSERT_TRUE(compare_double_array_ieee(ab, expected_ab, 1, 0.0), "dpbcon preserves ab");
        ASSERT_TRUE(compare_double_array_ieee(work, expected_work, 1, 0.0), "dpbcon preserves work");
        ASSERT_TRUE(iwork[0] == expected_iwork[0], "dpbcon preserves iwork");
    }

    TEST_CASE("1x1 conservative estimate");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        int ldab = 1;
        int info = -1;
        int iwork[1] = {0};
        double ab[1] = {2.0};
        double anorm = 4.0;
        double rcond = -1.0;
        double work[1] = {0.0};

        dpbcon_(&uplo, &n, &kd, ab, &ldab, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpbcon info");
        ASSERT_EQ_DBL(rcond, 0.5, 1.0E-12, "dpbcon rcond");
    }

    TEST_CASE("rejects negative KD");
    {
        char uplo = 'L';
        int n = 2;
        int kd = -1;
        int ldab = 1;
        int info = 0;
        int iwork[2] = {0, 0};
        double ab[2] = {2.0, 3.0};
        double anorm = 4.0;
        double rcond = -1.0;
        double work[2] = {0.0, 0.0};

        dpbcon_(&uplo, &n, &kd, ab, &ldab, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(-3, info, "dpbcon invalid kd info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dpbcon invalid kd rcond reset");
    }

    TEST_CASE("nonpositive ANORM leaves reciprocal condition number at zero");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        int info = -1;
        int iwork[2] = {0, 0};
        double ab[4] = {4.0, 0.25, 9.0, 0.5};
        double anorm = 0.0;
        double rcond = -1.0;
        double work[2] = {0.0, 0.0};

        dpbcon_(&uplo, &n, &kd, ab, &ldab, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpbcon nonpositive anorm info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dpbcon nonpositive anorm rcond");
    }

    TEST_CASE("lower-band storage reads the diagonal from row zero");
    {
        char uplo = 'L';
        int n = 3;
        int kd = 1;
        int ldab = 2;
        int info = -1;
        int iwork[3] = {0, 0, 0};
        double ab[6] = {4.0, 0.25, 9.0, 0.5, 16.0, 1.5};
        double anorm = 8.0;
        double rcond = -1.0;
        double work[3] = {0.0, 0.0, 0.0};

        dpbcon_(&uplo, &n, &kd, ab, &ldab, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpbcon lower info");
        ASSERT_EQ_DBL(rcond, 0.5, 1.0E-12, "dpbcon lower rcond");
    }

    TEST_CASE("nonpositive diagonal returns zero reciprocal condition number");
    {
        char uplo = 'L';
        int n = 3;
        int kd = 1;
        int ldab = 2;
        int info = -1;
        int iwork[3] = {0, 0, 0};
        double ab[6] = {4.0, 0.25, 0.0, 0.5, 16.0, 1.5};
        double anorm = 8.0;
        double rcond = -1.0;
        double work[3] = {0.0, 0.0, 0.0};

        dpbcon_(&uplo, &n, &kd, ab, &ldab, &anorm, &rcond, work, iwork, &info);

        ASSERT_EQ_INT(0, info, "dpbcon nonpositive diagonal info");
        ASSERT_EQ_DBL(rcond, 0.0, 0.0, "dpbcon nonpositive diagonal rcond");
    }
}

int main(void) {
    srand(42);
    test_dpbcon_basic();
    print_test_summary("dpbcon_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
