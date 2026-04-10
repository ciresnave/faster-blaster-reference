/* Deterministic tests for zgghrd_. */
#include "../test_common.h"
#include <math.h>

extern void zgghrd_(char *compq, char *compz, int *n, int *ilo, int *ihi, double _Complex *a, int *lda,
                    double _Complex *b, int *ldb, double _Complex *q, int *ldq, double _Complex *z, int *ldz,
                    int *info);

static void test_zgghrd_basic(void) {
    TEST_SUITE("zgghrd_ basic");

    TEST_CASE("Rejects negative n");
    {
        char compq = 'N';
        char compz = 'N';
        int n = -1, ilo = 1, ihi = 1, lda = 1, ldb = 1, ldq = 1, ldz = 1, info = 0;
        double _Complex a[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex q[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex z[1] = {0.0 + (0.0 * _Complex_I)};
        zgghrd_(&compq, &compz, &n, &ilo, &ihi, a, &lda, b, &ldb, q, &ldq, z, &ldz, &info);
        ASSERT_EQ_INT(-3, info, "zgghrd_ rejects negative n");
    }

    TEST_CASE("Initializes Q and Z for 1x1 input");
    {
        char compq = 'I';
        char compz = 'I';
        int n = 1, ilo = 1, ihi = 1, lda = 1, ldb = 1, ldq = 1, ldz = 1, info = -1;
        double _Complex a[1] = {2.0 + (0.0 * _Complex_I)};
        double _Complex b[1] = {3.0 + (0.0 * _Complex_I)};
        double _Complex q[1] = {0.0 + (0.0 * _Complex_I)};
        double _Complex z[1] = {0.0 + (0.0 * _Complex_I)};
        zgghrd_(&compq, &compz, &n, &ilo, &ihi, a, &lda, b, &ldb, q, &ldq, z, &ldz, &info);
        ASSERT_EQ_INT(0, info, "zgghrd_ succeeds on 1x1 input");
        ASSERT_EQ_DBL(1.0, creal(q[0]), 1.0e-12, "zgghrd_ initializes Q real part");
        ASSERT_EQ_DBL(0.0, cimag(q[0]), 1.0e-12, "zgghrd_ initializes Q imag part");
        ASSERT_EQ_DBL(1.0, creal(z[0]), 1.0e-12, "zgghrd_ initializes Z real part");
        ASSERT_EQ_DBL(0.0, cimag(z[0]), 1.0e-12, "zgghrd_ initializes Z imag part");
        ASSERT_EQ_DBL(2.0, cabs(a[0]), 1.0e-12, "zgghrd_ preserves |A(1,1)|");
        ASSERT_EQ_DBL(3.0, cabs(b[0]), 1.0e-12, "zgghrd_ preserves |B(1,1)|");
    }

    TEST_CASE("Reduces a 3x3 pair to Hessenberg-triangular form");
    {
        char compq = 'N';
        char compz = 'N';
        int n = 3, ilo = 1, ihi = 3, lda = 3, ldb = 3, info = -1;
        double _Complex a[9] = {1.0 + (0.0 * _Complex_I), 4.0 + (1.0 * _Complex_I), 7.0 + (2.0 * _Complex_I),
                                2.0 - (1.0 * _Complex_I), 5.0 + (0.0 * _Complex_I), 8.0 + (1.0 * _Complex_I),
                                3.0 + (0.0 * _Complex_I), 6.0 - (1.0 * _Complex_I), 9.0 + (0.0 * _Complex_I)};
        double _Complex b[9] = {5.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 4.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I),
                                0.0 + (0.0 * _Complex_I), 0.0 + (0.0 * _Complex_I), 3.0 + (0.0 * _Complex_I)};
        zgghrd_(&compq, &compz, &n, &ilo, &ihi, a, &lda, b, &ldb, NULL, NULL, NULL, NULL, &info);
        ASSERT_EQ_INT(0, info, "zgghrd_ reduces a simple pair");
        ASSERT_EQ_DBL(0.0, cabs(a[2]), 1.0e-10, "zgghrd_ zeros A(3,1)");
        ASSERT_EQ_DBL(0.0, cabs(b[1]), 1.0e-10, "zgghrd_ zeros B(2,1)");
        ASSERT_EQ_DBL(0.0, cabs(b[2]), 1.0e-10, "zgghrd_ zeros B(3,1)");
        ASSERT_EQ_DBL(0.0, cabs(b[5]), 1.0e-10, "zgghrd_ zeros B(3,2)");
    }
}

int main(void) {
    srand(42);
    test_zgghrd_basic();
    print_test_summary("zgghrd_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
