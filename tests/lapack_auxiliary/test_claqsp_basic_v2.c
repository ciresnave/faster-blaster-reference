/* Additional deterministic tests for claqsp_. */
#include "../test_common.h"

extern void claqsp_(char *uplo, int *n, float _Complex *ap, float *s, float *scond, float *amax, char *equed);

static void test_claqsp_upper_subset_nonunit_layout(void) {
    TEST_SUITE("claqsp_ v2");
    TEST_CASE("Scales the upper active subset in a non-unit packed layout");
    {
        char uplo = 'U';
        int n = 3;
        float _Complex ap[8] = {
            (1.0F + (10.0F * _Complex_I)), (7.0F + (70.0F * _Complex_I)), (2.0F + (20.0F * _Complex_I)),
            (11.0F + (110.0F * _Complex_I)), (13.0F + (130.0F * _Complex_I)), (3.0F + (30.0F * _Complex_I)),
            (200.0F + (200.0F * _Complex_I)), (201.0F + (201.0F * _Complex_I)),
        };
        float s[3] = {2.0F, 3.0F, 5.0F};
        float scond = 0.05F;
        float amax = 130.0F;
        char equed = '?';

        claqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsp_ scales the upper subset");
        ASSERT_EQ_FLT(4.0F, crealf(ap[0]), 1.0e-5F, "claqsp_ scales the first upper subset real entry");
        ASSERT_EQ_FLT(40.0F, cimagf(ap[0]), 1.0e-5F, "claqsp_ scales the first upper subset imaginary entry");
        ASSERT_EQ_FLT(42.0F, crealf(ap[1]), 1.0e-5F, "claqsp_ scales the upper subset off-diagonal real entry");
        ASSERT_EQ_FLT(420.0F, cimagf(ap[1]), 1.0e-4F, "claqsp_ scales the upper subset off-diagonal imaginary entry");
        ASSERT_EQ_FLT(18.0F, crealf(ap[2]), 1.0e-5F, "claqsp_ scales the upper subset diagonal real entry");
        ASSERT_EQ_FLT(180.0F, cimagf(ap[2]), 1.0e-4F, "claqsp_ scales the upper subset diagonal imaginary entry");
        ASSERT_EQ_FLT(110.0F, crealf(ap[3]), 1.0e-5F, "claqsp_ scales the upper subset second-column real entry");
        ASSERT_EQ_FLT(1100.0F, cimagf(ap[3]), 1.0e-3F, "claqsp_ scales the upper subset second-column imaginary entry");
        ASSERT_EQ_FLT(200.0F, crealf(ap[6]), 0.0F, "claqsp_ leaves trailing upper subset buffer real entries untouched");
        ASSERT_EQ_FLT(200.0F, cimagf(ap[6]), 0.0F, "claqsp_ leaves trailing upper subset buffer imaginary entries untouched");
    }
}

static void test_claqsp_lower_subset_nonunit_layout(void) {
    TEST_CASE("Scales the lower active subset in a non-unit packed layout");
    {
        char uplo = 'L';
        int n = 3;
        float _Complex ap[8] = {
            (1.0F + (10.0F * _Complex_I)), (7.0F + (70.0F * _Complex_I)), (11.0F + (110.0F * _Complex_I)),
            (2.0F + (20.0F * _Complex_I)), (13.0F + (130.0F * _Complex_I)), (3.0F + (30.0F * _Complex_I)),
            (200.0F + (200.0F * _Complex_I)), (201.0F + (201.0F * _Complex_I)),
        };
        float s[3] = {2.0F, 3.0F, 5.0F};
        float scond = 0.05F;
        float amax = 130.0F;
        char equed = '?';

        claqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsp_ scales the lower subset");
        ASSERT_EQ_FLT(4.0F, crealf(ap[0]), 1.0e-5F, "claqsp_ scales the first lower subset real entry");
        ASSERT_EQ_FLT(40.0F, cimagf(ap[0]), 1.0e-5F, "claqsp_ scales the first lower subset imaginary entry");
        ASSERT_EQ_FLT(42.0F, crealf(ap[1]), 1.0e-5F, "claqsp_ scales the lower subset off-diagonal real entry");
        ASSERT_EQ_FLT(420.0F, cimagf(ap[1]), 1.0e-4F, "claqsp_ scales the lower subset off-diagonal imaginary entry");
        ASSERT_EQ_FLT(110.0F, crealf(ap[2]), 1.0e-5F, "claqsp_ scales the lower subset tall real entry");
        ASSERT_EQ_FLT(1100.0F, cimagf(ap[2]), 1.0e-3F, "claqsp_ scales the lower subset tall imaginary entry");
        ASSERT_EQ_FLT(18.0F, crealf(ap[3]), 1.0e-5F, "claqsp_ scales the lower subset diagonal real entry");
        ASSERT_EQ_FLT(180.0F, cimagf(ap[3]), 1.0e-4F, "claqsp_ scales the lower subset diagonal imaginary entry");
        ASSERT_EQ_FLT(200.0F, crealf(ap[6]), 0.0F, "claqsp_ leaves trailing lower subset buffer real entries untouched");
        ASSERT_EQ_FLT(200.0F, cimagf(ap[6]), 0.0F, "claqsp_ leaves trailing lower subset buffer imaginary entries untouched");
    }
}

static void test_claqsp_detects_invalid_uplo_nonunit_layout(void) {
    TEST_CASE("Detects an invalid uplo selector in a non-unit packed layout and uses lower subset storage");
    {
        char uplo = 'X';
        int n = 3;
        float _Complex ap[8] = {
            (1.0F + (10.0F * _Complex_I)), (7.0F + (70.0F * _Complex_I)), (2.0F + (20.0F * _Complex_I)),
            (11.0F + (110.0F * _Complex_I)), (13.0F + (130.0F * _Complex_I)), (3.0F + (30.0F * _Complex_I)),
            (200.0F + (200.0F * _Complex_I)), (201.0F + (201.0F * _Complex_I)),
        };
        float s[3] = {2.0F, 3.0F, 5.0F};
        float scond = 0.05F;
        float amax = 130.0F;
        char equed = '?';

        claqsp_(&uplo, &n, ap, s, &scond, &amax, &equed);

        ASSERT_EQ_INT('Y', equed, "claqsp_ detects invalid uplo by using lower-storage handling");
        ASSERT_EQ_FLT(4.0F, crealf(ap[0]), 1.0e-5F, "claqsp_ scales the lower fallback first real entry");
        ASSERT_EQ_FLT(40.0F, cimagf(ap[0]), 1.0e-5F, "claqsp_ scales the lower fallback first imaginary entry");
        ASSERT_EQ_FLT(42.0F, crealf(ap[1]), 1.0e-5F, "claqsp_ scales the lower fallback second real entry");
        ASSERT_EQ_FLT(420.0F, cimagf(ap[1]), 1.0e-4F, "claqsp_ scales the lower fallback second imaginary entry");
        ASSERT_EQ_FLT(20.0F, crealf(ap[2]), 1.0e-5F, "claqsp_ scales the invalid-uplo lower subset tall real entry");
        ASSERT_EQ_FLT(200.0F, cimagf(ap[2]), 1.0e-4F, "claqsp_ scales the invalid-uplo lower subset tall imaginary entry");
        ASSERT_EQ_FLT(99.0F, crealf(ap[3]), 1.0e-5F, "claqsp_ scales the invalid-uplo lower subset diagonal real entry");
        ASSERT_EQ_FLT(990.0F, cimagf(ap[3]), 1.0e-3F, "claqsp_ scales the invalid-uplo lower subset diagonal imaginary entry");
        ASSERT_EQ_FLT(200.0F, crealf(ap[6]), 0.0F, "claqsp_ leaves invalid-uplo trailing subset buffer real entries untouched");
        ASSERT_EQ_FLT(200.0F, cimagf(ap[6]), 0.0F, "claqsp_ leaves invalid-uplo trailing subset buffer imaginary entries untouched");
    }
}

int main(void) {
    srand(42);
    test_claqsp_upper_subset_nonunit_layout();
    test_claqsp_lower_subset_nonunit_layout();
    test_claqsp_detects_invalid_uplo_nonunit_layout();
    print_test_summary("claqsp_ v2");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}