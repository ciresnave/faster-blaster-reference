/* Test for dpbtrf_ - smoke test (n=0 quick-return) */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dpbtrf_basic(void) {
    TEST_SUITE("dpbtrf_ basic");

    TEST_CASE("n=0 quick-return preserves guards");
    {
        char uplo = 'L';
        int n = 0;
        int kd = 0;
        double ab[1] = {NAN};
        int ldab = 1;
        int info = -123;
        const double expected_ab[1] = {NAN};

        dpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_TRUE(info == 0, "dpbtrf_ info for n=0");
        ASSERT_TRUE(compare_double_array_ieee(ab, expected_ab, 1, 0.0), "dpbtrf_ preserves AB");
    }

    TEST_CASE("invalid uplo reports argument error");
    {
        char uplo = 'X';
        int n = 1;
        int kd = 0;
        double ab[1] = {4.0};
        int ldab = 1;
        int info = 0;

        dpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-1, info, "dpbtrf invalid uplo info");
    }

    TEST_CASE("negative kd reports argument error");
    {
        char uplo = 'L';
        int n = 1;
        int kd = -1;
        double ab[1] = {4.0};
        int ldab = 1;
        int info = 0;

        dpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-3, info, "dpbtrf negative kd info");
    }

    TEST_CASE("negative n reports argument error");
    {
        char uplo = 'L';
        int n = -1;
        int kd = 0;
        double ab[1] = {4.0};
        int ldab = 1;
        int info = 0;

        dpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-2, info, "dpbtrf negative n info");
    }

    TEST_CASE("short band leading dimension reports argument error");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        double ab[2] = {4.0, 1.0};
        int ldab = 1;
        int info = 0;

        dpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(-5, info, "dpbtrf short ldab info");
    }

    TEST_CASE("non positive definite diagonal reports failure");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        double ab[1] = {0.0};
        int ldab = 1;
        int info = 0;

        dpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(1, info, "dpbtrf non positive definite info");
    }

    TEST_CASE("1x1 lower-factor factorization returns expected root");
    {
        char uplo = 'L';
        int n = 1;
        int kd = 0;
        double ab[1] = {4.0};
        int ldab = 1;
        int info = -1;

        dpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "dpbtrf factor info");
        ASSERT_EQ_DBL(ab[0], 2.0, 1.0E-12, "dpbtrf factor value");
    }

    TEST_CASE("2x2 lower-band factorization scales the subdiagonal and updates the trailing pivot");
    {
        char uplo = 'L';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        double ab[4] = {4.0, 2.0, 5.0, 99.0};
        int info = -1;

        dpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "dpbtrf lower 2x2 info");
        ASSERT_EQ_DBL(ab[0], 2.0, 1.0E-12, "dpbtrf lower 2x2 d0");
        ASSERT_EQ_DBL(ab[1], 1.0, 1.0E-12, "dpbtrf lower 2x2 subdiag");
        ASSERT_EQ_DBL(ab[2], 2.0, 1.0E-12, "dpbtrf lower 2x2 d1");
        ASSERT_EQ_DBL(ab[3], 99.0, 0.0, "dpbtrf lower 2x2 padding preserved");
    }

    TEST_CASE("2x2 upper-band factorization scales the superdiagonal and updates the trailing pivot");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int ldab = 2;
        double ab[4] = {77.0, 4.0, 2.0, 5.0};
        int info = -1;

        dpbtrf_(&uplo, &n, &kd, ab, &ldab, &info);

        ASSERT_EQ_INT(0, info, "dpbtrf upper 2x2 info");
        ASSERT_EQ_DBL(ab[0], 77.0, 0.0, "dpbtrf upper 2x2 padding preserved");
        ASSERT_EQ_DBL(ab[1], 2.0, 1.0E-12, "dpbtrf upper 2x2 d0");
        ASSERT_EQ_DBL(ab[2], 1.0, 1.0E-12, "dpbtrf upper 2x2 superdiag");
        ASSERT_EQ_DBL(ab[3], 2.0, 1.0E-12, "dpbtrf upper 2x2 d1");
    }
}

int main(void) {
    srand(42);
    test_dpbtrf_basic();
    print_test_summary("dpbtrf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
