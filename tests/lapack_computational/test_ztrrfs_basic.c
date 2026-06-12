#include "../test_common.h"
#include <blas_reference.h>

#define TRRFS_LABEL "ztrrfs"
#define TRRFS_MATRIX_TYPE double _Complex
#define TRRFS_REAL_TYPE double
#define TRRFS_CALL ztrrfs_
#define TRRFS_COMPLEX_ZERO 0.0
#define TRRFS_COMPLEX_ONE 1.0
#define TRRFS_COMPLEX_FOUR 4.0
#define TRRFS_REAL_ZERO 0.0
#define TRRFS_ASSERT_REAL_EQ(actual, expected, label) ASSERT_EQ_DBL((actual), (expected), 1.0E-12, (label))

#include "trrfs_complex_test_template.h"

static void test_ztrrfs_refinement_cases(void) {
    TEST_CASE("ztrrfs: upper non-transposed refinement corrects the solution");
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
        double rwork[2] = {0.0, 0.0};
        double _Complex a[4] = {2.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I,
                    1.0 + 0.0 * _Complex_I, 4.0 + 0.0 * _Complex_I};
        double _Complex b[2] = {3.0 + 0.0 * _Complex_I, 4.0 + 0.0 * _Complex_I};
        double _Complex x[2] = {0.5 + 0.0 * _Complex_I, 1.0 + 0.0 * _Complex_I};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};

        ztrrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ztrrfs upper correction info");
        ASSERT_EQ_DBL(1.0, creal(x[0]), 1.0E-12, "ztrrfs upper x0 real");
        ASSERT_EQ_DBL(0.0, cimag(x[0]), 1.0E-12, "ztrrfs upper x0 imag");
        ASSERT_EQ_DBL(1.0, creal(x[1]), 1.0E-12, "ztrrfs upper x1 real");
        ASSERT_EQ_DBL(0.0, cimag(x[1]), 1.0E-12, "ztrrfs upper x1 imag");
        ASSERT_EQ_DBL(0.5, ferr[0], 1.0E-12, "ztrrfs upper ferr");
        ASSERT_EQ_DBL(0.2, berr[0], 1.0E-12, "ztrrfs upper berr");
    }

    TEST_CASE("ztrrfs: lower transposed refinement distinguishes transpose from conjugate-transpose");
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
        double rwork[2] = {0.0, 0.0};
        double _Complex a[4] = {1.0 + 1.0 * _Complex_I, 1.0 + 0.0 * _Complex_I,
                    0.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I};
        double _Complex b[2] = {4.0 + 0.0 * _Complex_I, 4.0 + 0.0 * _Complex_I};
        double _Complex x[2] = {0.0 + 0.0 * _Complex_I, 2.0 + 0.0 * _Complex_I};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};

        ztrrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ztrrfs lower trans correction info");
        ASSERT_EQ_DBL(1.0, creal(x[0]), 1.0E-12, "ztrrfs lower trans x0 real");
        ASSERT_EQ_DBL(-1.0, cimag(x[0]), 1.0E-12, "ztrrfs lower trans x0 imag");
        ASSERT_EQ_DBL(2.0, creal(x[1]), 1.0E-12, "ztrrfs lower trans x1 real");
        ASSERT_EQ_DBL(0.0, cimag(x[1]), 1.0E-12, "ztrrfs lower trans x1 imag");
        ASSERT_EQ_DBL(0.7071067811865476, ferr[0], 1.0E-12, "ztrrfs lower trans ferr");
        ASSERT_EQ_DBL(1.0 / 3.0, berr[0], 1.0E-12, "ztrrfs lower trans berr");
    }

    TEST_CASE("ztrrfs: lower conjugate-transposed refinement corrects the solution");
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
        double rwork[2] = {0.0, 0.0};
        double _Complex a[4] = {2.0 + 0.0 * _Complex_I, 3.0 + 1.0 * _Complex_I,
                    0.0 + 0.0 * _Complex_I, 4.0 + 0.0 * _Complex_I};
        double _Complex b[2] = {5.0 - 1.0 * _Complex_I, 4.0 + 0.0 * _Complex_I};
        double _Complex x[2] = {1.0 + 0.0 * _Complex_I, 0.5 + 0.0 * _Complex_I};
        double ferr[1] = {-1.0};
        double berr[1] = {-1.0};
        double _Complex work[2] = {0.0 + 0.0 * _Complex_I, 0.0 + 0.0 * _Complex_I};

        ztrrfs_(&uplo, &trans, &diag, &n, &nrhs, a, &lda, b, &ldb, x, &ldx, ferr, berr, work, rwork, &info);

        ASSERT_EQ_INT(0, info, "ztrrfs lower conj correction info");
        ASSERT_EQ_DBL(1.0, creal(x[0]), 1.0E-12, "ztrrfs lower conj x0 real");
        ASSERT_EQ_DBL(0.0, cimag(x[0]), 1.0E-12, "ztrrfs lower conj x0 imag");
        ASSERT_EQ_DBL(1.0, creal(x[1]), 1.0E-12, "ztrrfs lower conj x1 real");
        ASSERT_EQ_DBL(0.0, cimag(x[1]), 1.0E-12, "ztrrfs lower conj x1 imag");
        ASSERT_EQ_DBL(0.5, ferr[0], 1.0E-12, "ztrrfs lower conj ferr");
        ASSERT_EQ_DBL(1.0 / 3.0, berr[0], 1.0E-12, "ztrrfs lower conj berr");
    }
}

int main(void) {
    TRRFS_RUN_COMPLEX_TESTS();
    test_ztrrfs_refinement_cases();
    print_test_summary("ztrrfs_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
