/* Deterministic tests for sgivnm_. */
#include "../test_common.h"

extern void sgivnm_(float *a, float *b, float *c, float *s, float *r);

static void test_sgivnm_basic(void) {
    TEST_SUITE("sgivnm_ basic");

    TEST_CASE("Returns identity rotation when b is zero");
    {
        float a = 3.0f;
        float b = 0.0f;
        float c = 0.0f;
        float s = 0.0f;
        float r = 0.0f;

        sgivnm_(&a, &b, &c, &s, &r);

        ASSERT_EQ_FLT(c, 1.0f, 1.0e-6f, "sgivnm b=0 cosine");
        ASSERT_EQ_FLT(s, 0.0f, 1.0e-6f, "sgivnm b=0 sine");
        ASSERT_EQ_FLT(r, 3.0f, 1.0e-6f, "sgivnm b=0 radius");
    }

    TEST_CASE("Returns unit sine when a is zero");
    {
        float a = 0.0f;
        float b = -4.0f;
        float c = 0.0f;
        float s = 0.0f;
        float r = 0.0f;

        sgivnm_(&a, &b, &c, &s, &r);

        ASSERT_EQ_FLT(c, 0.0f, 1.0e-6f, "sgivnm a=0 cosine");
        ASSERT_EQ_FLT(s, 1.0f, 1.0e-6f, "sgivnm a=0 sine");
        ASSERT_EQ_FLT(r, -4.0f, 1.0e-6f, "sgivnm a=0 radius");
    }

    TEST_CASE("Matches the 3-4-5 rotation");
    {
        float a = 3.0f;
        float b = 4.0f;
        float c = 0.0f;
        float s = 0.0f;
        float r = 0.0f;
        float unit_norm;

        sgivnm_(&a, &b, &c, &s, &r);

        unit_norm = (c * c) + (s * s);
        ASSERT_EQ_FLT(c, 0.6f, 1.0e-6f, "sgivnm cosine");
        ASSERT_EQ_FLT(s, 0.8f, 1.0e-6f, "sgivnm sine");
        ASSERT_EQ_FLT(r, 5.0f, 1.0e-6f, "sgivnm radius");
        ASSERT_EQ_FLT(unit_norm, 1.0f, 1.0e-6f, "sgivnm unit norm");
    }

    TEST_CASE("Remains finite for large scaled inputs");
    {
        float a = 3.0e30f;
        float b = 4.0e30f;
        float c = 0.0f;
        float s = 0.0f;
        float r = 0.0f;
        float unit_norm;

        sgivnm_(&a, &b, &c, &s, &r);

        unit_norm = (c * c) + (s * s);
        ASSERT_TRUE(isfinite(c), "sgivnm scaled cosine finite");
        ASSERT_TRUE(isfinite(s), "sgivnm scaled sine finite");
        ASSERT_TRUE(isfinite(r), "sgivnm scaled radius finite");
        ASSERT_EQ_FLT(unit_norm, 1.0f, 1.0e-5f, "sgivnm scaled unit norm");
        ASSERT_EQ_FLT(r, 5.0e30f, 1.0e25f, "sgivnm scaled radius");
    }
}

int main(void) {
    srand(42);
    test_sgivnm_basic();
    print_test_summary("sgivnm_");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
