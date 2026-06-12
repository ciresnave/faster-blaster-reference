/* Focused tests for dpoequ_ */
#include "../test_common.h"
#include <blas_reference.h>

static void test_dpoequ_basic(void) {
    TEST_SUITE("dpoequ_ basic");

    TEST_CASE("Zero size quick-return");
    {
        int n = 0;
        int lda = 1;
        int info = -1;
        double A[1] = {0.0};
        double s[1] = {-1.0};
        double scond = -1.0;
        double amax = -1.0;

        dpoequ_(&n, A, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "dpoequ n=0 info");
        ASSERT_EQ_DBL(scond, 1.0, 1.0e-12, "dpoequ n=0 scond");
        ASSERT_EQ_DBL(amax, 0.0, 1.0e-12, "dpoequ n=0 amax");
    }

    TEST_CASE("Negative order reports argument error");
    {
        int n = -2;
        int lda = 1;
        int info = 0;
        double A[1] = {0.0};
        double s[1] = {0.0};
        double scond = 0.0;
        double amax = 0.0;

        dpoequ_(&n, A, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(-1, info, "dpoequ negative n info");
    }

    TEST_CASE("Invalid lda reports argument error");
    {
        int n = 2;
        int lda = 1;
        int info = 0;
        double A[2] = {4.0, 0.0};
        double s[2] = {0.0, 0.0};
        double scond = 0.0;
        double amax = 0.0;

        dpoequ_(&n, A, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(-3, info, "dpoequ invalid lda info");
    }

    TEST_CASE("Nonpositive diagonal reports first bad index");
    {
        int n = 2;
        int lda = 2;
        int info = 0;
        double A[4] = {9.0, 0.0, 0.0, 0.0};
        double s[2] = {0.0, 0.0};
        double scond = 0.0;
        double amax = -1.0;

        dpoequ_(&n, A, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(2, info, "dpoequ zero diagonal info");
        ASSERT_EQ_DBL(amax, 9.0, 1.0e-12, "dpoequ zero diagonal amax");
    }

    TEST_CASE("Diagonal scaling factors use min and max diagonal entries");
    {
        int n = 2;
        int lda = 2;
        int info = -1;
        double A[4] = {9.0, 1.0, 1.0, 25.0};
        double s[2] = {0.0, 0.0};
        double scond = 0.0;
        double amax = 0.0;

        dpoequ_(&n, A, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "dpoequ scaling info");
        ASSERT_EQ_DBL(s[0], 1.0 / 3.0, 1.0e-12, "dpoequ s[0]");
        ASSERT_EQ_DBL(s[1], 0.2, 1.0e-12, "dpoequ s[1]");
        ASSERT_EQ_DBL(scond, 0.6, 1.0e-12, "dpoequ scond");
        ASSERT_EQ_DBL(amax, 25.0, 1.0e-12, "dpoequ amax");
    }
}

int main(void) {
    srand(42);
    test_dpoequ_basic();
    print_test_summary("dpoequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
