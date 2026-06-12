#include "../test_common.h"
#include <blas_reference.h>

#define TRRFS_LABEL "ctrrfs"
#define TRRFS_MATRIX_TYPE float _Complex
#define TRRFS_REAL_TYPE float
#define TRRFS_CALL ctrrfs_
#define TRRFS_COMPLEX_ZERO 0.0F
#define TRRFS_COMPLEX_ONE 1.0F
#define TRRFS_COMPLEX_FOUR 4.0F
#define TRRFS_REAL_ZERO 0.0F
#define TRRFS_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_FLT((actual), (expected), 1.0E-7F, (label))

#include "trrfs_complex_test_template.h"

static void test_ctrrfs_refinement_cases(void) {
    TEST_CASE("ctrrfs: upper non-transposed refinement corrects the solution");
    {
        char uplo = 'U';
        char trans = 'N';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        float rwork[2] = {0.0F, 0.0F};
        float _Complex a[4] = {2.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I,
                       1.0F + 0.0F * _Complex_I, 4.0F + 0.0F * _Complex_I};
        float _Complex b[2] = {3.0F + 0.0F * _Complex_I, 4.0F + 0.0F * _Complex_I};
        float _Complex x[2] = {0.5F + 0.0F * _Complex_I, 1.0F + 0.0F * _Complex_I};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};

        ctrrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ctrrfs upper correction info");
        ASSERT_EQ_FLT(1.0F, crealf(x[0]), 1.0E-6F, "ctrrfs upper x0 real");
        ASSERT_EQ_FLT(0.0F, cimagf(x[0]), 1.0E-6F, "ctrrfs upper x0 imag");
        ASSERT_EQ_FLT(1.0F, crealf(x[1]), 1.0E-6F, "ctrrfs upper x1 real");
        ASSERT_EQ_FLT(0.0F, cimagf(x[1]), 1.0E-6F, "ctrrfs upper x1 imag");
        ASSERT_EQ_FLT(0.5F, ferr[0], 1.0E-6F, "ctrrfs upper ferr");
        ASSERT_EQ_FLT(0.2F, berr[0], 1.0E-6F, "ctrrfs upper berr");
    }

    TEST_CASE("ctrrfs: lower transposed refinement distinguishes transpose from conjugate-transpose");
    {
        char uplo = 'L';
        char trans = 'T';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        float rwork[2] = {0.0F, 0.0F};
        float _Complex a[4] = {1.0F + 1.0F * _Complex_I, 1.0F + 0.0F * _Complex_I,
                       0.0F + 0.0F * _Complex_I, 2.0F + 0.0F * _Complex_I};
        float _Complex b[2] = {4.0F + 0.0F * _Complex_I, 4.0F + 0.0F * _Complex_I};
        float _Complex x[2] = {0.0F + 0.0F * _Complex_I, 2.0F + 0.0F * _Complex_I};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};

        ctrrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ctrrfs lower trans correction info");
        ASSERT_EQ_FLT(1.0F, crealf(x[0]), 1.0E-6F, "ctrrfs lower trans x0 real");
        ASSERT_EQ_FLT(-1.0F, cimagf(x[0]), 1.0E-6F, "ctrrfs lower trans x0 imag");
        ASSERT_EQ_FLT(2.0F, crealf(x[1]), 1.0E-6F, "ctrrfs lower trans x1 real");
        ASSERT_EQ_FLT(0.0F, cimagf(x[1]), 1.0E-6F, "ctrrfs lower trans x1 imag");
        ASSERT_EQ_FLT(0.70710677F, ferr[0], 1.0E-6F, "ctrrfs lower trans ferr");
        ASSERT_EQ_FLT(1.0F / 3.0F, berr[0], 1.0E-6F, "ctrrfs lower trans berr");
    }

    TEST_CASE("ctrrfs: lower conjugate-transposed refinement corrects the solution");
    {
        char uplo = 'L';
        char trans = 'C';
        char diag = 'N';
        int n = 2;
        int nrhs = 1;
        int lda = 2;
        int ldb = 2;
        int ldx = 2;
        int info = -1;
        float rwork[2] = {0.0F, 0.0F};
        float _Complex a[4] = {2.0F + 0.0F * _Complex_I, 3.0F + 1.0F * _Complex_I,
                       0.0F + 0.0F * _Complex_I, 4.0F + 0.0F * _Complex_I};
        float _Complex b[2] = {5.0F - 1.0F * _Complex_I, 4.0F + 0.0F * _Complex_I};
        float _Complex x[2] = {1.0F + 0.0F * _Complex_I, 0.5F + 0.0F * _Complex_I};
        float ferr[1] = {-1.0F};
        float berr[1] = {-1.0F};
        float _Complex work[2] = {0.0F + 0.0F * _Complex_I, 0.0F + 0.0F * _Complex_I};

        ctrrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ctrrfs lower conj correction info");
        ASSERT_EQ_FLT(1.0F, crealf(x[0]), 1.0E-6F, "ctrrfs lower conj x0 real");
        ASSERT_EQ_FLT(0.0F, cimagf(x[0]), 1.0E-6F, "ctrrfs lower conj x0 imag");
        ASSERT_EQ_FLT(1.0F, crealf(x[1]), 1.0E-6F, "ctrrfs lower conj x1 real");
        ASSERT_EQ_FLT(0.0F, cimagf(x[1]), 1.0E-6F, "ctrrfs lower conj x1 imag");
        ASSERT_EQ_FLT(0.5F, ferr[0], 1.0E-6F, "ctrrfs lower conj ferr");
        ASSERT_EQ_FLT(1.0F / 3.0F, berr[0], 1.0E-6F, "ctrrfs lower conj berr");
    }
}

int main(void) {
    TRRFS_RUN_COMPLEX_TESTS();
    test_ctrrfs_refinement_cases();
    print_test_summary("ctrrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
