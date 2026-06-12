#include "../test_common.h"
#include <blas_reference.h>

static void test_zpoequ_basic(void) {
    TEST_SUITE("zpoequ_ basic");

    TEST_CASE("Zero size quick-return");
    {
        int n = 0;
        int lda = 1;
        int info = -1;
        double _Complex a[1] = {0.0};
        double s[1] = {-1.0};
        double scond = -1.0;
        double amax = -1.0;

        zpoequ_(&n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "zpoequ n=0 info");
        ASSERT_EQ_DBL(scond, 1.0, 1.0e-12, "zpoequ n=0 scond");
        ASSERT_EQ_DBL(amax, 0.0, 1.0e-12, "zpoequ n=0 amax");
    }

    TEST_CASE("Negative order reports argument error");
    {
        int n = -2;
        int lda = 1;
        int info = 0;
        double _Complex a[1] = {0.0};
        double s[1] = {0.0};
        double scond = 0.0;
        double amax = 0.0;

        zpoequ_(&n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(-1, info, "zpoequ negative n info");
    }

    TEST_CASE("Invalid lda reports argument error");
    {
        int n = 2;
        int lda = 1;
        int info = 0;
        double _Complex a[2] = {9.0, 0.0};
        double s[2] = {0.0, 0.0};
        double scond = 0.0;
        double amax = 0.0;

        zpoequ_(&n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(-3, info, "zpoequ invalid lda info");
    }

    TEST_CASE("Nonpositive diagonal reports first bad index");
    {
        int n = 2;
        int lda = 2;
        int info = 0;
        double _Complex a[4] = {9.0, 0.0, 0.0, 0.0};
        double s[2] = {0.0, 0.0};
        double scond = 0.0;
        double amax = -1.0;

        zpoequ_(&n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(2, info, "zpoequ zero diagonal info");
        ASSERT_EQ_DBL(amax, 9.0, 1.0e-12, "zpoequ zero diagonal amax");
    }

    TEST_CASE("Diagonal scaling factors use min and max diagonal entries");
    {
        int n = 2;
        int lda = 2;
        int info = -1;
        double _Complex a[4] = {9.0, 1.0, 1.0, 25.0};
        double s[2] = {0.0, 0.0};
        double scond = 0.0;
        double amax = 0.0;

        zpoequ_(&n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "zpoequ scaling info");
        ASSERT_EQ_DBL(s[0], 1.0 / 3.0, 1.0e-12, "zpoequ s[0]");
        ASSERT_EQ_DBL(s[1], 0.2, 1.0e-12, "zpoequ s[1]");
        ASSERT_EQ_DBL(scond, 0.6, 1.0e-12, "zpoequ scond");
        ASSERT_EQ_DBL(amax, 25.0, 1.0e-12, "zpoequ amax");
    }
}

int main(void) {
    srand(42);
    test_zpoequ_basic();
    print_test_summary("zpoequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
