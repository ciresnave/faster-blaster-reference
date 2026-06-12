#include <math.h>

#ifndef LANGE_LABEL
#error "LANGE_LABEL must be defined before including lange_test_template.h"
#endif

#ifndef LANGE_REAL_TYPE
#error "LANGE_REAL_TYPE must be defined before including lange_test_template.h"
#endif

#ifndef LANGE_MATRIX_TYPE
#error "LANGE_MATRIX_TYPE must be defined before including lange_test_template.h"
#endif

#ifndef LANGE_CALL
#error "LANGE_CALL must be defined before including lange_test_template.h"
#endif

#ifndef LANGE_VALUE
#error "LANGE_VALUE must be defined before including lange_test_template.h"
#endif

#ifndef LANGE_ASSERT_REAL_EQ
#error "LANGE_ASSERT_REAL_EQ must be defined before including lange_test_template.h"
#endif

#ifndef LANGE_EXPECTED_MAX
#error "LANGE_EXPECTED_MAX must be defined before including lange_test_template.h"
#endif

#ifndef LANGE_EXPECTED_ONE
#error "LANGE_EXPECTED_ONE must be defined before including lange_test_template.h"
#endif

#ifndef LANGE_EXPECTED_INF
#error "LANGE_EXPECTED_INF must be defined before including lange_test_template.h"
#endif

static void LANGE_TEST_EMPTY_MATRIX(void) {
    char norm = '1';
    int m = 0;
    int n = 0;
    int lda = 1;
    LANGE_MATRIX_TYPE a[1] = {LANGE_VALUE(0.0, 0.0)};
    LANGE_REAL_TYPE work[1] = {(LANGE_REAL_TYPE)0};
    LANGE_REAL_TYPE result;

    TEST_CASE(LANGE_LABEL ": empty matrix returns zero");
    result = LANGE_CALL(&norm, &m, &n, a, &lda, work);
    LANGE_ASSERT_REAL_EQ(result, (LANGE_REAL_TYPE)0, LANGE_LABEL " empty matrix norm");
}

static void LANGE_TEST_INVALID_NORM(void) {
    char norm = 'Q';
    int m = 1;
    int n = 1;
    int lda = 1;
    LANGE_MATRIX_TYPE a[1] = {LANGE_VALUE(2.0, 0.0)};
    LANGE_REAL_TYPE work[1] = {(LANGE_REAL_TYPE)0};
    LANGE_REAL_TYPE result;

    TEST_CASE(LANGE_LABEL ": invalid norm returns sentinel");
    result = LANGE_CALL(&norm, &m, &n, a, &lda, work);
    LANGE_ASSERT_REAL_EQ(result, (LANGE_REAL_TYPE)-1, LANGE_LABEL " invalid norm sentinel");
}

static void LANGE_TEST_MAX_NORM(void) {
    char norm = 'M';
    int m = 2;
    int n = 2;
    int lda = 2;
    LANGE_MATRIX_TYPE a[4] = {
        LANGE_VALUE(1.0, 0.0), LANGE_VALUE(3.0, 0.0),
        LANGE_VALUE(-2.0, 0.0), LANGE_VALUE(4.0, 0.0)
    };
    LANGE_REAL_TYPE work[2] = {(LANGE_REAL_TYPE)0, (LANGE_REAL_TYPE)0};
    LANGE_REAL_TYPE result;

    TEST_CASE(LANGE_LABEL ": max norm matches element magnitude");
    result = LANGE_CALL(&norm, &m, &n, a, &lda, work);
    LANGE_ASSERT_REAL_EQ(result, LANGE_EXPECTED_MAX, LANGE_LABEL " max norm");
}

static void LANGE_TEST_ONE_NORM(void) {
    char norm = 'O';
    int m = 2;
    int n = 2;
    int lda = 2;
    LANGE_MATRIX_TYPE a[4] = {
        LANGE_VALUE(1.0, 0.0), LANGE_VALUE(3.0, 0.0),
        LANGE_VALUE(-2.0, 0.0), LANGE_VALUE(4.0, 0.0)
    };
    LANGE_REAL_TYPE work[2] = {(LANGE_REAL_TYPE)0, (LANGE_REAL_TYPE)0};
    LANGE_REAL_TYPE result;

    TEST_CASE(LANGE_LABEL ": one norm matches max column sum");
    result = LANGE_CALL(&norm, &m, &n, a, &lda, work);
    LANGE_ASSERT_REAL_EQ(result, LANGE_EXPECTED_ONE, LANGE_LABEL " one norm");
}

static void LANGE_TEST_INFINITY_NORM(void) {
    char norm = 'I';
    int m = 2;
    int n = 2;
    int lda = 2;
    LANGE_MATRIX_TYPE a[4] = {
        LANGE_VALUE(1.0, 0.0), LANGE_VALUE(3.0, 0.0),
        LANGE_VALUE(-2.0, 0.0), LANGE_VALUE(4.0, 0.0)
    };
    LANGE_REAL_TYPE work[2] = {(LANGE_REAL_TYPE)0, (LANGE_REAL_TYPE)0};
    LANGE_REAL_TYPE result;

    TEST_CASE(LANGE_LABEL ": infinity norm matches max row sum");
    result = LANGE_CALL(&norm, &m, &n, a, &lda, work);
    LANGE_ASSERT_REAL_EQ(result, LANGE_EXPECTED_INF, LANGE_LABEL " infinity norm");
}

static void LANGE_TEST_ZERO_FROBENIUS(void) {
    char norm = 'F';
    int m = 2;
    int n = 2;
    int lda = 2;
    LANGE_MATRIX_TYPE a[4] = {
        LANGE_VALUE(0.0, 0.0), LANGE_VALUE(0.0, 0.0),
        LANGE_VALUE(0.0, 0.0), LANGE_VALUE(0.0, 0.0)
    };
    LANGE_REAL_TYPE work[2] = {(LANGE_REAL_TYPE)0, (LANGE_REAL_TYPE)0};
    LANGE_REAL_TYPE result;

    TEST_CASE(LANGE_LABEL ": zero matrix Frobenius norm is zero");
    result = LANGE_CALL(&norm, &m, &n, a, &lda, work);
    ASSERT_TRUE(!isnan((double)result), LANGE_LABEL " zero Frobenius is not NaN");
    LANGE_ASSERT_REAL_EQ(result, (LANGE_REAL_TYPE)0, LANGE_LABEL " zero Frobenius norm");
}

static void LANGE_RUN_TESTS(void) {
    TEST_SUITE(LANGE_LABEL " basic");
    LANGE_TEST_EMPTY_MATRIX();
    LANGE_TEST_INVALID_NORM();
    LANGE_TEST_MAX_NORM();
    LANGE_TEST_ONE_NORM();
    LANGE_TEST_INFINITY_NORM();
    LANGE_TEST_ZERO_FROBENIUS();
}