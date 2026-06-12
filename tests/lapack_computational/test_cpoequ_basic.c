#include "../test_common.h"
#include <blas_reference.h>

static void test_cpoequ_basic(void) {
    TEST_SUITE("cpoequ_ basic");

    TEST_CASE("Zero size quick-return");
    {
        int n = 0;
        int lda = 1;
        int info = -1;
        float _Complex a[1] = {0.0f};
        float s[1] = {-1.0f};
        float scond = -1.0f;
        float amax = -1.0f;

        cpoequ_(&n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "cpoequ n=0 info");
        ASSERT_EQ_FLT(scond, 1.0f, 1.0e-7f, "cpoequ n=0 scond");
        ASSERT_EQ_FLT(amax, 0.0f, 1.0e-7f, "cpoequ n=0 amax");
    }

    TEST_CASE("Negative order reports argument error");
    {
        int n = -2;
        int lda = 1;
        int info = 0;
        float _Complex a[1] = {0.0f};
        float s[1] = {0.0f};
        float scond = 0.0f;
        float amax = 0.0f;

        cpoequ_(&n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(-1, info, "cpoequ negative n info");
    }

    TEST_CASE("Invalid lda reports argument error");
    {
        int n = 2;
        int lda = 1;
        int info = 0;
        float _Complex a[2] = {4.0f, 0.0f};
        float s[2] = {0.0f, 0.0f};
        float scond = 0.0f;
        float amax = 0.0f;

        cpoequ_(&n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(-3, info, "cpoequ invalid lda info");
    }

    TEST_CASE("Nonpositive diagonal reports first bad index");
    {
        int n = 2;
        int lda = 2;
        int info = 0;
        float _Complex a[4] = {4.0f, 0.0f, 0.0f, 0.0f};
        float s[2] = {0.0f, 0.0f};
        float scond = 0.0f;
        float amax = -1.0f;

        cpoequ_(&n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(2, info, "cpoequ zero diagonal info");
        ASSERT_EQ_FLT(amax, 4.0f, 1.0e-7f, "cpoequ zero diagonal amax");
    }

    TEST_CASE("Diagonal scaling factors use min and max diagonal entries");
    {
        int n = 2;
        int lda = 2;
        int info = -1;
        float _Complex a[4] = {4.0f, 1.0f, 1.0f, 16.0f};
        float s[2] = {0.0f, 0.0f};
        float scond = 0.0f;
        float amax = 0.0f;

        cpoequ_(&n, a, &lda, s, &scond, &amax, &info);

        ASSERT_EQ_INT(0, info, "cpoequ scaling info");
        ASSERT_EQ_FLT(s[0], 0.5f, 1.0e-7f, "cpoequ s[0]");
        ASSERT_EQ_FLT(s[1], 0.25f, 1.0e-7f, "cpoequ s[1]");
        ASSERT_EQ_FLT(scond, 0.5f, 1.0e-7f, "cpoequ scond");
        ASSERT_EQ_FLT(amax, 16.0f, 1.0e-7f, "cpoequ amax");
    }
}

int main(void) {
    srand(42);
    test_cpoequ_basic();
    print_test_summary("cpoequ_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
