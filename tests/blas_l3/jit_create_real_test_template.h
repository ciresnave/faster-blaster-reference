#include "../test_common.h"

#ifndef JIT_CREATE_FN
#error "JIT_CREATE_FN must be defined"
#endif

#ifndef JIT_CREATE_GET_PTR_FN
#error "JIT_CREATE_GET_PTR_FN must be defined"
#endif

#ifndef JIT_CREATE_DESTROY_FN
#error "JIT_CREATE_DESTROY_FN must be defined"
#endif

#ifndef JIT_CREATE_LABEL
#error "JIT_CREATE_LABEL must be defined"
#endif

#ifndef JIT_CREATE_VALUE_TYPE
#error "JIT_CREATE_VALUE_TYPE must be defined"
#endif

#ifndef JIT_CREATE_KERNEL_TYPE
#error "JIT_CREATE_KERNEL_TYPE must be defined"
#endif

#ifndef JIT_CREATE_ALPHA_ONE
#error "JIT_CREATE_ALPHA_ONE must be defined"
#endif

#ifndef JIT_CREATE_BETA_ZERO
#error "JIT_CREATE_BETA_ZERO must be defined"
#endif

#ifndef JIT_CREATE_BETA_ONE
#error "JIT_CREATE_BETA_ONE must be defined"
#endif

#ifndef JIT_CREATE_TRUE_MIN
#error "JIT_CREATE_TRUE_MIN must be defined"
#endif

#ifndef JIT_CREATE_COMPARE
#error "JIT_CREATE_COMPARE must be defined"
#endif

#ifndef JIT_CREATE_IEEE_COMPARE
#error "JIT_CREATE_IEEE_COMPARE must be defined"
#endif

static void test_jit_create_rejects_null_jitter(void) {
    TEST_CASE(JIT_CREATE_LABEL " rejects null jitter");

    int status = JIT_CREATE_FN(NULL, 'N', 'N', 2, 2, 2, JIT_CREATE_ALPHA_ONE, 2, 2, JIT_CREATE_BETA_ZERO, 2);

    ASSERT_EQ_INT(status, -1, JIT_CREATE_LABEL " null jitter status");
}

static void test_jit_create_rejects_nonpositive_shape(void) {
    TEST_CASE(JIT_CREATE_LABEL " rejects nonpositive shape");

    void *handle = (void *)0x1;
    int status = JIT_CREATE_FN(&handle, 'N', 'N', 0, 2, 2, JIT_CREATE_ALPHA_ONE, 2, 2, JIT_CREATE_BETA_ZERO, 2);

    ASSERT_EQ_INT(status, -1, JIT_CREATE_LABEL " zero rows status");
    ASSERT_TRUE(handle == (void *)0x1, JIT_CREATE_LABEL " zero rows keeps handle untouched");
}

static void test_jit_create_rejects_invalid_leading_dimension(void) {
    TEST_CASE(JIT_CREATE_LABEL " rejects invalid leading dimension");

    void *handle = (void *)0x1;
    int status = JIT_CREATE_FN(&handle, 'N', 'N', 2, 2, 2, JIT_CREATE_ALPHA_ONE, 2, 2, JIT_CREATE_BETA_ZERO, 0);

    ASSERT_EQ_INT(status, -1, JIT_CREATE_LABEL " invalid ldc status");
    ASSERT_TRUE(handle == (void *)0x1, JIT_CREATE_LABEL " invalid ldc keeps handle untouched");
}

static void test_jit_create_transpose_numeric_result(void) {
    TEST_CASE(JIT_CREATE_LABEL " transpose numeric result");

    void *handle = NULL;
    int status = JIT_CREATE_FN(&handle, 'T', 'N', 2, 2, 2, JIT_CREATE_ALPHA_ONE, 2, 2, JIT_CREATE_BETA_ONE, 2);
    ASSERT_EQ_INT(status, 0, JIT_CREATE_LABEL " valid create status");
    ASSERT_TRUE(handle != NULL, JIT_CREATE_LABEL " valid create handle");

    JIT_CREATE_KERNEL_TYPE kernel = (JIT_CREATE_KERNEL_TYPE)JIT_CREATE_GET_PTR_FN(handle);
    ASSERT_TRUE(kernel != NULL, JIT_CREATE_LABEL " valid create kernel");

    JIT_CREATE_VALUE_TYPE a[4] = {1, 3, 2, 4};
    JIT_CREATE_VALUE_TYPE b[4] = {5, 7, 6, 8};
    JIT_CREATE_VALUE_TYPE c[4] = {1, 1, 1, 1};
    JIT_CREATE_VALUE_TYPE expected[4] = {27, 39, 31, 45};
    kernel(handle, a, b, c);

    JIT_CREATE_COMPARE(c, expected, 4, JIT_CREATE_LABEL " transpose result");
    JIT_CREATE_DESTROY_FN(handle);
}

static void test_jit_create_kernel_ignores_null_jitter(void) {
    TEST_CASE(JIT_CREATE_LABEL " kernel ignores null jitter");

    void *handle = NULL;
    int status = JIT_CREATE_FN(&handle, 'N', 'N', 2, 2, 2, JIT_CREATE_ALPHA_ONE, 2, 2, JIT_CREATE_BETA_ZERO, 2);
    ASSERT_EQ_INT(status, 0, JIT_CREATE_LABEL " null jitter guard create status");
    ASSERT_TRUE(handle != NULL, JIT_CREATE_LABEL " null jitter guard create handle");

    JIT_CREATE_KERNEL_TYPE kernel = (JIT_CREATE_KERNEL_TYPE)JIT_CREATE_GET_PTR_FN(handle);
    ASSERT_TRUE(kernel != NULL, JIT_CREATE_LABEL " null jitter guard kernel");

    JIT_CREATE_VALUE_TYPE a[4] = {1, 3, 2, 4};
    JIT_CREATE_VALUE_TYPE b[4] = {5, 7, 6, 8};
    JIT_CREATE_VALUE_TYPE c[4] = {NAN, -0.0, INFINITY, JIT_CREATE_TRUE_MIN};
    JIT_CREATE_VALUE_TYPE expected[4] = {NAN, -0.0, INFINITY, JIT_CREATE_TRUE_MIN};
    kernel(NULL, a, b, c);

    JIT_CREATE_IEEE_COMPARE(c, expected, 4, JIT_CREATE_LABEL " null jitter leaves output untouched");
    JIT_CREATE_DESTROY_FN(handle);
}

int main(void) {
    TEST_SUITE(JIT_CREATE_LABEL "_basic");
    test_jit_create_rejects_null_jitter();
    test_jit_create_rejects_nonpositive_shape();
    test_jit_create_rejects_invalid_leading_dimension();
    test_jit_create_transpose_numeric_result();
    test_jit_create_kernel_ignores_null_jitter();
    print_test_summary(JIT_CREATE_LABEL "_basic");
    return (global_stats.failed_tests > 0) ? 1 : 0;
}
