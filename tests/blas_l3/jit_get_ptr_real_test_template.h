#include "../test_common.h"

#ifndef JIT_GET_PTR_CREATE_FN
#error "JIT_GET_PTR_CREATE_FN must be defined"
#endif

#ifndef JIT_GET_PTR_FN
#error "JIT_GET_PTR_FN must be defined"
#endif

#ifndef JIT_GET_PTR_DESTROY_FN
#error "JIT_GET_PTR_DESTROY_FN must be defined"
#endif

#ifndef JIT_GET_PTR_LABEL
#error "JIT_GET_PTR_LABEL must be defined"
#endif

#ifndef JIT_GET_PTR_VALUE_TYPE
#error "JIT_GET_PTR_VALUE_TYPE must be defined"
#endif

#ifndef JIT_GET_PTR_KERNEL_TYPE
#error "JIT_GET_PTR_KERNEL_TYPE must be defined"
#endif

#ifndef JIT_GET_PTR_ALPHA_ONE
#error "JIT_GET_PTR_ALPHA_ONE must be defined"
#endif

#ifndef JIT_GET_PTR_BETA_ZERO
#error "JIT_GET_PTR_BETA_ZERO must be defined"
#endif

#ifndef JIT_GET_PTR_BETA_ONE
#error "JIT_GET_PTR_BETA_ONE must be defined"
#endif

#ifndef JIT_GET_PTR_COMPARE
#error "JIT_GET_PTR_COMPARE must be defined"
#endif

#define JIT_GET_PTR_COMPARE_REAL_IEEE(actual, expected, count)                                                         \
    _Generic(*(actual), float: compare_float_array_ieee, double: compare_double_array_ieee)(                           \
        (actual), (expected), (count), _Generic(*(actual), float: 1.0e-5F, double: 1.0e-12))

static void test_jit_get_ptr_rejects_null_handle(void) {
    TEST_CASE(JIT_GET_PTR_LABEL " rejects null handle");

    ASSERT_TRUE(JIT_GET_PTR_FN(NULL) == NULL, JIT_GET_PTR_LABEL " null handle result");
}

static void test_jit_get_ptr_returns_non_null_for_valid_handle(void) {
    TEST_CASE(JIT_GET_PTR_LABEL " returns non-null for valid handle");

    void *handle = NULL;
    int status =
        JIT_GET_PTR_CREATE_FN(&handle, 'N', 'N', 2, 2, 2, JIT_GET_PTR_ALPHA_ONE, 2, 2, JIT_GET_PTR_BETA_ZERO, 2);
    ASSERT_EQ_INT(status, 0, JIT_GET_PTR_LABEL " valid create status");
    ASSERT_TRUE(handle != NULL, JIT_GET_PTR_LABEL " valid create handle");
    ASSERT_TRUE(JIT_GET_PTR_FN(handle) != NULL, JIT_GET_PTR_LABEL " valid get ptr");
    JIT_GET_PTR_DESTROY_FN(handle);
}

static void test_jit_get_ptr_transpose_numeric_result(void) {
    TEST_CASE(JIT_GET_PTR_LABEL " transpose numeric result");

    void *handle = NULL;
    int status =
        JIT_GET_PTR_CREATE_FN(&handle, 'T', 'N', 2, 2, 2, JIT_GET_PTR_ALPHA_ONE, 2, 2, JIT_GET_PTR_BETA_ONE, 2);
    ASSERT_EQ_INT(status, 0, JIT_GET_PTR_LABEL " transpose create status");
    ASSERT_TRUE(handle != NULL, JIT_GET_PTR_LABEL " transpose create handle");

    JIT_GET_PTR_KERNEL_TYPE kernel = (JIT_GET_PTR_KERNEL_TYPE)JIT_GET_PTR_FN(handle);
    ASSERT_TRUE(kernel != NULL, JIT_GET_PTR_LABEL " transpose kernel");

    JIT_GET_PTR_VALUE_TYPE a[4] = {1, 3, 2, 4};
    JIT_GET_PTR_VALUE_TYPE b[4] = {5, 7, 6, 8};
    JIT_GET_PTR_VALUE_TYPE c[4] = {1, 1, 1, 1};
    JIT_GET_PTR_VALUE_TYPE expected[4] = {27, 39, 31, 45};
    kernel(handle, a, b, c);

    ASSERT_TRUE(JIT_GET_PTR_COMPARE_REAL_IEEE(c, expected, 4), JIT_GET_PTR_LABEL " transpose result");
    JIT_GET_PTR_DESTROY_FN(handle);
}

static void test_jit_get_ptr_kernel_ignores_null_jitter(void) {
    TEST_CASE(JIT_GET_PTR_LABEL " kernel ignores null jitter");

    void *handle = NULL;
    int status =
        JIT_GET_PTR_CREATE_FN(&handle, 'N', 'N', 2, 2, 2, JIT_GET_PTR_ALPHA_ONE, 2, 2, JIT_GET_PTR_BETA_ZERO, 2);
    ASSERT_EQ_INT(status, 0, JIT_GET_PTR_LABEL " null jitter create status");
    ASSERT_TRUE(handle != NULL, JIT_GET_PTR_LABEL " null jitter create handle");

    JIT_GET_PTR_KERNEL_TYPE kernel = (JIT_GET_PTR_KERNEL_TYPE)JIT_GET_PTR_FN(handle);
    ASSERT_TRUE(kernel != NULL, JIT_GET_PTR_LABEL " null jitter kernel");

    JIT_GET_PTR_VALUE_TYPE a[4] = {1, 3, 2, 4};
    JIT_GET_PTR_VALUE_TYPE b[4] = {5, 7, 6, 8};
    JIT_GET_PTR_VALUE_TYPE c[4] = {NAN, -0.0, INFINITY, -INFINITY};
    JIT_GET_PTR_VALUE_TYPE expected[4] = {NAN, -0.0, INFINITY, -INFINITY};
    kernel(NULL, a, b, c);

    ASSERT_TRUE(JIT_GET_PTR_COMPARE_REAL_IEEE(c, expected, 4),
                JIT_GET_PTR_LABEL " null jitter leaves output untouched");
    JIT_GET_PTR_DESTROY_FN(handle);
}

int main(void) {
    TEST_SUITE(JIT_GET_PTR_LABEL "_basic");
    test_jit_get_ptr_rejects_null_handle();
    test_jit_get_ptr_returns_non_null_for_valid_handle();
    test_jit_get_ptr_transpose_numeric_result();
    test_jit_get_ptr_kernel_ignores_null_jitter();
    print_test_summary(JIT_GET_PTR_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
