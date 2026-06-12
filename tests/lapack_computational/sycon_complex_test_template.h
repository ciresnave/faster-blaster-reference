#ifndef SYCON_LABEL
#error "SYCON_LABEL must be defined before including sycon_complex_test_template.h"
#endif

#ifndef SYCON_COMPLEX_TYPE
#error "SYCON_COMPLEX_TYPE must be defined before including sycon_complex_test_template.h"
#endif

#ifndef SYCON_REAL_TYPE
#error "SYCON_REAL_TYPE must be defined before including sycon_complex_test_template.h"
#endif

#ifndef SYCON_CALL
#error "SYCON_CALL must be defined before including sycon_complex_test_template.h"
#endif

#ifndef SYCON_COMPLEX_ZERO
#error "SYCON_COMPLEX_ZERO must be defined before including sycon_complex_test_template.h"
#endif

#ifndef SYCON_COMPLEX_TWO
#error "SYCON_COMPLEX_TWO must be defined before including sycon_complex_test_template.h"
#endif

#ifndef SYCON_REAL_ZERO
#error "SYCON_REAL_ZERO must be defined before including sycon_complex_test_template.h"
#endif

#ifndef SYCON_REAL_ONE
#error "SYCON_REAL_ONE must be defined before including sycon_complex_test_template.h"
#endif

#ifndef SYCON_ASSERT_REAL_EQ
#error "SYCON_ASSERT_REAL_EQ must be defined before including sycon_complex_test_template.h"
#endif

static void SYCON_TEST_INVALID_UPLO(void) {
    char uplo = 'X';
    int n = 1;
    int lda = 1;
    int ipiv[1] = {1};
    int info = 123;
    SYCON_COMPLEX_TYPE a[1] = {SYCON_COMPLEX_TWO};
    SYCON_REAL_TYPE anorm = SYCON_REAL_ONE;
    SYCON_REAL_TYPE rcond = SYCON_REAL_ZERO;
    SYCON_COMPLEX_TYPE work[2] = {SYCON_COMPLEX_ZERO, SYCON_COMPLEX_ZERO};

    TEST_CASE(SYCON_LABEL ": invalid uplo sets info=-1");
    SYCON_CALL(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);
    ASSERT_EQ_INT(info, -1, SYCON_LABEL " invalid uplo info");
}

static void SYCON_TEST_INVALID_N(void) {
    char uplo = 'U';
    int n = -1;
    int lda = 1;
    int ipiv[1] = {1};
    int info = 123;
    SYCON_COMPLEX_TYPE a[1] = {SYCON_COMPLEX_TWO};
    SYCON_REAL_TYPE anorm = SYCON_REAL_ONE;
    SYCON_REAL_TYPE rcond = SYCON_REAL_ZERO;
    SYCON_COMPLEX_TYPE work[2] = {SYCON_COMPLEX_ZERO, SYCON_COMPLEX_ZERO};

    TEST_CASE(SYCON_LABEL ": invalid n sets info=-2");
    SYCON_CALL(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);
    ASSERT_EQ_INT(info, -2, SYCON_LABEL " invalid n info");
}

static void SYCON_TEST_INVALID_LDA(void) {
    char uplo = 'U';
    int n = 2;
    int lda = 1;
    int ipiv[2] = {1, 2};
    int info = 123;
    SYCON_COMPLEX_TYPE a[2] = {SYCON_COMPLEX_TWO, SYCON_COMPLEX_ZERO};
    SYCON_REAL_TYPE anorm = SYCON_REAL_ONE;
    SYCON_REAL_TYPE rcond = SYCON_REAL_ZERO;
    SYCON_COMPLEX_TYPE work[4] = {SYCON_COMPLEX_ZERO, SYCON_COMPLEX_ZERO, SYCON_COMPLEX_ZERO, SYCON_COMPLEX_ZERO};

    TEST_CASE(SYCON_LABEL ": invalid lda sets info=-4");
    SYCON_CALL(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);
    ASSERT_EQ_INT(info, -4, SYCON_LABEL " invalid lda info");
}

static void SYCON_TEST_INVALID_ANORM(void) {
    char uplo = 'U';
    int n = 1;
    int lda = 1;
    int ipiv[1] = {1};
    int info = 123;
    SYCON_COMPLEX_TYPE a[1] = {SYCON_COMPLEX_TWO};
    SYCON_REAL_TYPE anorm = -SYCON_REAL_ONE;
    SYCON_REAL_TYPE rcond = SYCON_REAL_ZERO;
    SYCON_COMPLEX_TYPE work[2] = {SYCON_COMPLEX_ZERO, SYCON_COMPLEX_ZERO};

    TEST_CASE(SYCON_LABEL ": negative anorm sets info=-6");
    SYCON_CALL(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);
    ASSERT_EQ_INT(info, -6, SYCON_LABEL " invalid anorm info");
}

static void SYCON_TEST_ZERO_SIZE(void) {
    char uplo = 'U';
    int n = 0;
    int lda = 1;
    int ipiv[1] = {1};
    int info = -77;
    SYCON_COMPLEX_TYPE a[1] = {SYCON_COMPLEX_TWO};
    SYCON_REAL_TYPE anorm = SYCON_REAL_ONE;
    SYCON_REAL_TYPE rcond = -SYCON_REAL_ONE;
    SYCON_COMPLEX_TYPE work[2] = {SYCON_COMPLEX_ZERO, SYCON_COMPLEX_ZERO};

    TEST_CASE(SYCON_LABEL ": n=0 returns rcond=1");
    SYCON_CALL(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);
    ASSERT_EQ_INT(info, 0, SYCON_LABEL " n=0 info");
    SYCON_ASSERT_REAL_EQ(rcond, SYCON_REAL_ONE, SYCON_LABEL " n=0 rcond");
}

static void SYCON_TEST_ZERO_ANORM(void) {
    char uplo = 'U';
    int n = 1;
    int lda = 1;
    int ipiv[1] = {1};
    int info = -77;
    SYCON_COMPLEX_TYPE a[1] = {SYCON_COMPLEX_TWO};
    SYCON_REAL_TYPE anorm = SYCON_REAL_ZERO;
    SYCON_REAL_TYPE rcond = -SYCON_REAL_ONE;
    SYCON_COMPLEX_TYPE work[2] = {SYCON_COMPLEX_ZERO, SYCON_COMPLEX_ZERO};

    TEST_CASE(SYCON_LABEL ": zero anorm returns rcond=0");
    SYCON_CALL(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);
    ASSERT_EQ_INT(info, 0, SYCON_LABEL " zero anorm info");
    SYCON_ASSERT_REAL_EQ(rcond, SYCON_REAL_ZERO, SYCON_LABEL " zero anorm rcond");
}

static void SYCON_TEST_ONE_BY_ONE_RCOND(void) {
    char uplo = 'U';
    int n = 1;
    int lda = 1;
    int ipiv[1] = {1};
    int info = -77;
    SYCON_COMPLEX_TYPE a[1] = {SYCON_COMPLEX_TWO};
    SYCON_REAL_TYPE anorm = (SYCON_REAL_TYPE)2.0;
    SYCON_REAL_TYPE rcond = SYCON_REAL_ZERO;
    SYCON_COMPLEX_TYPE work[2] = {SYCON_COMPLEX_ZERO, SYCON_COMPLEX_ZERO};

    TEST_CASE(SYCON_LABEL ": 1x1 factorization reports rcond=1");
    SYCON_CALL(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, &info);
    ASSERT_EQ_INT(info, 0, SYCON_LABEL " 1x1 info");
    SYCON_ASSERT_REAL_EQ(rcond, SYCON_REAL_ONE, SYCON_LABEL " 1x1 rcond");
}

static void SYCON_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(SYCON_LABEL " basic");
    SYCON_TEST_INVALID_UPLO();
    SYCON_TEST_INVALID_N();
    SYCON_TEST_INVALID_LDA();
    SYCON_TEST_INVALID_ANORM();
    SYCON_TEST_ZERO_SIZE();
    SYCON_TEST_ZERO_ANORM();
    SYCON_TEST_ONE_BY_ONE_RCOND();
}
