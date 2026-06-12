/* Test for cconst_ref */
#include "../test_common.h"
#include <stdlib.h>

extern float _Complex cconst_ref(char name);

static void test_cconst_basic(void) {
    TEST_SUITE("cconst_ref basic");

    TEST_CASE("returns the documented branch constants");
    {
        float _Complex value_i = cconst_ref('I');
        float _Complex value_i_lower = cconst_ref('i');
        float _Complex value_o = cconst_ref('O');
        float _Complex value_u = cconst_ref('U');

        ASSERT_EQ_FLT(__real__(value_i), 0.0F, 0.0F, "I real");
        ASSERT_EQ_FLT(__imag__(value_i), 1.0F, 0.0F, "I imag");
        ASSERT_EQ_FLT(__real__(value_i_lower), 0.0F, 0.0F, "i real");
        ASSERT_EQ_FLT(__imag__(value_i_lower), 1.0F, 0.0F, "i imag");
        ASSERT_EQ_FLT(__real__(value_o), 0.0F, 0.0F, "O real");
        ASSERT_EQ_FLT(__imag__(value_o), 0.0F, 0.0F, "O imag");
        ASSERT_EQ_FLT(__real__(value_u), 1.0F, 0.0F, "U real");
        ASSERT_EQ_FLT(__imag__(value_u), 0.0F, 0.0F, "U imag");
    }

    TEST_CASE("accepts lowercase zero and one selectors");
    {
        float _Complex value_o = cconst_ref('o');
        float _Complex value_u = cconst_ref('u');

        ASSERT_EQ_FLT(__real__(value_o), 0.0F, 0.0F, "o real");
        ASSERT_EQ_FLT(__imag__(value_o), 0.0F, 0.0F, "o imag");
        ASSERT_EQ_FLT(__real__(value_u), 1.0F, 0.0F, "u real");
        ASSERT_EQ_FLT(__imag__(value_u), 0.0F, 0.0F, "u imag");
    }

    TEST_CASE("returns zero for unsupported selectors");
    {
        float _Complex value = cconst_ref('X');

        ASSERT_EQ_FLT(__real__(value), 0.0F, 0.0F, "default real");
        ASSERT_EQ_FLT(__imag__(value), 0.0F, 0.0F, "default imag");
    }
}

int main(void) {
    srand(42);
    test_cconst_basic();
    print_test_summary("cconst_ref");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
