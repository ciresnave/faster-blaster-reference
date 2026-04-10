/* Deterministic tests for zggrqf_. */
#include "../test_common.h"

#include <math.h>

extern void zggrqf_(int *m, int *p, int *n, double _Complex *a, int *lda, double _Complex *taua, double _Complex *b,
                    int *ldb, double _Complex *taub, double _Complex *work, int *lwork, int *info);

static void test_zggrqf_basic(void) {
    TEST_SUITE("zggrqf_ basic");

    TEST_CASE("Rejects negative p");
    {
        int m = 1;
        int p = -1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 1;
        int info = 0;
        double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex taua[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex taub[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zggrqf_(&m, &p, &n, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, -2, "zggrqf_ rejects negative p");
    }

    TEST_CASE("Rejects ldb smaller than p");
    {
        int m = 1;
        int p = 2;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 4;
        int info = 0;
        double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex taua[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[2] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};
        double _Complex taub[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[4] = {0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                       0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I)};

        zggrqf_(&m, &p, &n, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, -8, "zggrqf_ rejects ldb < p");
    }

    TEST_CASE("Workspace query returns positive size");
    {
        int m = 1;
        int p = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = -1;
        int info = -1;
        double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex taua[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex taub[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[1] = {0.0 + (0.0 * _Complex_I)};

        zggrqf_(&m, &p, &n, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zggrqf_ workspace query succeeds");
        ASSERT_TRUE(creal(work[0]) >= 1.0, "zggrqf_ workspace query returns positive size");
    }

    TEST_CASE("Scalar coupled factorization preserves magnitudes");
    {
        int m = 1;
        int p = 1;
        int n = 1;
        int lda = 1;
        int ldb = 1;
        int lwork = 8;
        int info = -1;
        double _Complex a[1] = {2.0 + (0.0 * _Complex_I)};
        double _Complex taua[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {3.0 + (0.0 * _Complex_I)};
        double _Complex taub[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex work[8] = {0.0 + (0.0 * _Complex_I)};

        zggrqf_(&m, &p, &n, a, &lda, taua, b, &ldb, taub, work, &lwork, &info);
        ASSERT_EQ_INT(info, 0, "zggrqf_ factors 1x1 pair");
        ASSERT_EQ_DBL(cabs(a[0]), 2.0, 1.0e-12, "zggrqf_ preserves |A(1,1)|");
        ASSERT_EQ_DBL(cabs(b[0]), 3.0, 1.0e-12, "zggrqf_ preserves |B(1,1)|");
    }
}

int main(void) {
    srand(42);
    test_zggrqf_basic();
    print_test_summary("zggrqf_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}