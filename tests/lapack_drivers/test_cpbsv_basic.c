
/* Deterministic tests for cpbsv_. */
#include "../test_common.h"

extern void cpbsv_(char *uplo, int *n, int *kd, int *nrhs, float _Complex *ab, int *ldab, float _Complex *b, int *ldb,
                   int *info);

static float _Complex make_complex_float(float real_part, float imag_part) {
    return real_part + (imag_part * _Complex_I);
}

static void test_cpbsv_basic(void) {
    TEST_SUITE("cpbsv_ basic");

    TEST_CASE("Solves a 2x2 upper-stored Hermitian positive definite banded system");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldb = 2;
        int info = -1;
        float _Complex ab[4] = {
            make_complex_float(0.0F, 0.0F),
            make_complex_float(4.0F, 0.0F),
            make_complex_float(1.0F, -1.0F),
            make_complex_float(3.0F, 0.0F),
        };
        float _Complex b[2] = {
            make_complex_float(5.0F, 1.0F),
            make_complex_float(6.0F, -1.0F),
        };

        cpbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(info, 0, "cpbsv_ returns success");
        ASSERT_EQ_FLT(crealf(b[0]), 1.0F, 1.0e-5F, "cpbsv_ solves x[0].real");
        ASSERT_EQ_FLT(cimagf(b[0]), 1.0F, 1.0e-5F, "cpbsv_ solves x[0].imag");
        ASSERT_EQ_FLT(crealf(b[1]), 2.0F, 1.0e-5F, "cpbsv_ solves x[1].real");
        ASSERT_EQ_FLT(cimagf(b[1]), -1.0F, 1.0e-5F, "cpbsv_ solves x[1].imag");
    }

    TEST_CASE("Reports the first non-positive pivot for a non-HPD banded matrix");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 2;
        int ldb = 2;
        int info = -1;
        float _Complex ab[4] = {
            make_complex_float(0.0F, 0.0F),
            make_complex_float(1.0F, 0.0F),
            make_complex_float(2.0F, 0.0F),
            make_complex_float(1.0F, 0.0F),
        };
        float _Complex b[2] = {
            make_complex_float(7.0F, -2.0F),
            make_complex_float(3.0F, 1.0F),
        };

        cpbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(info, 2, "cpbsv_ reports the failing second pivot");
        ASSERT_EQ_FLT(crealf(b[0]), 7.0F, 0.0F, "cpbsv_ leaves B[0].real unchanged on factorization failure");
        ASSERT_EQ_FLT(cimagf(b[0]), -2.0F, 0.0F, "cpbsv_ leaves B[0].imag unchanged on factorization failure");
        ASSERT_EQ_FLT(crealf(b[1]), 3.0F, 0.0F, "cpbsv_ leaves B[1].real unchanged on factorization failure");
        ASSERT_EQ_FLT(cimagf(b[1]), 1.0F, 0.0F, "cpbsv_ leaves B[1].imag unchanged on factorization failure");
    }

    TEST_CASE("Rejects an undersized band-storage leading dimension");
    {
        char uplo = 'U';
        int n = 2;
        int kd = 1;
        int nrhs = 1;
        int ldab = 1;
        int ldb = 2;
        int info = 0;
        float _Complex ab[4] = {
            make_complex_float(0.0F, 0.0F),
            make_complex_float(4.0F, 0.0F),
            make_complex_float(1.0F, -1.0F),
            make_complex_float(3.0F, 0.0F),
        };
        float _Complex b[2] = {
            make_complex_float(123.0F, -7.0F),
            make_complex_float(5.0F, 6.0F),
        };

        cpbsv_(&uplo, &n, &kd, &nrhs, ab, &ldab, b, &ldb, &info);

        ASSERT_EQ_INT(info, -6, "cpbsv_ reports an invalid band-storage leading dimension");
        ASSERT_EQ_FLT(crealf(b[0]), 123.0F, 0.0F, "cpbsv_ leaves B[0].real unchanged on validation failure");
        ASSERT_EQ_FLT(cimagf(b[0]), -7.0F, 0.0F, "cpbsv_ leaves B[0].imag unchanged on validation failure");
        ASSERT_EQ_FLT(crealf(b[1]), 5.0F, 0.0F, "cpbsv_ leaves B[1].real unchanged on validation failure");
        ASSERT_EQ_FLT(cimagf(b[1]), 6.0F, 0.0F, "cpbsv_ leaves B[1].imag unchanged on validation failure");
    }
}

int main(void) {
    srand(42);
    test_cpbsv_basic();
    print_test_summary("cpbsv_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
