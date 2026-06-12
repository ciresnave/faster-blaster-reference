#ifndef SYCON_LABEL
#error "SYCON_LABEL must be defined before including sycon_real_test_template.h"
#endif

#ifndef SYCON_SCALAR_TYPE
#error "SYCON_SCALAR_TYPE must be defined before including sycon_real_test_template.h"
#endif

#ifndef SYCON_CALL
#error "SYCON_CALL must be defined before including sycon_real_test_template.h"
#endif

#ifndef SYCON_ZERO
#error "SYCON_ZERO must be defined before including sycon_real_test_template.h"
#endif

#ifndef SYCON_ONE
#error "SYCON_ONE must be defined before including sycon_real_test_template.h"
#endif

#ifndef SYCON_TWO
#error "SYCON_TWO must be defined before including sycon_real_test_template.h"
#endif

#ifndef SYCON_ASSERT_REAL_EQ
#error "SYCON_ASSERT_REAL_EQ must be defined before including sycon_real_test_template.h"
#endif

static void SYCON_TEST_INVALID_UPLO(void) {
    char uplo = 'X';
    int n = 1;
    int lda = 1;
    int ipiv[1] = {1};
    int iwork[1] = {0};
    int info = 123;
    SYCON_SCALAR_TYPE a[1] = {SYCON_TWO};
    SYCON_SCALAR_TYPE anorm = SYCON_ONE;
    SYCON_SCALAR_TYPE rcond = SYCON_ZERO;
    SYCON_SCALAR_TYPE work[2] = {SYCON_ZERO, SYCON_ZERO};

    TEST_CASE(SYCON_LABEL ": invalid uplo sets info=-1");
    SYCON_CALL(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, -1, SYCON_LABEL " invalid uplo info");
}

static void SYCON_TEST_INVALID_N(void) {
    char uplo = 'U';
    int n = -1;
    int lda = 1;
    int ipiv[1] = {1};
    int iwork[1] = {0};
    int info = 123;
    SYCON_SCALAR_TYPE a[1] = {SYCON_TWO};
    SYCON_SCALAR_TYPE anorm = SYCON_ONE;
    SYCON_SCALAR_TYPE rcond = SYCON_ZERO;
    SYCON_SCALAR_TYPE work[2] = {SYCON_ZERO, SYCON_ZERO};

    TEST_CASE(SYCON_LABEL ": invalid n sets info=-2");
    SYCON_CALL(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, -2, SYCON_LABEL " invalid n info");
}

static void SYCON_TEST_INVALID_LDA(void) {
    char uplo = 'U';
    int n = 2;
    int lda = 1;
    int ipiv[2] = {1, 2};
    int iwork[2] = {0, 0};
    int info = 123;
    SYCON_SCALAR_TYPE a[2] = {SYCON_ONE, SYCON_ZERO};
    SYCON_SCALAR_TYPE anorm = SYCON_ONE;
    SYCON_SCALAR_TYPE rcond = SYCON_ZERO;
    SYCON_SCALAR_TYPE work[4] = {SYCON_ZERO, SYCON_ZERO, SYCON_ZERO, SYCON_ZERO};

    TEST_CASE(SYCON_LABEL ": invalid lda sets info=-4");
    SYCON_CALL(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, -4, SYCON_LABEL " invalid lda info");
}

static void SYCON_TEST_INVALID_ANORM(void) {
    char uplo = 'U';
    int n = 1;
    int lda = 1;
    int ipiv[1] = {1};
    int iwork[1] = {0};
    int info = 123;
    SYCON_SCALAR_TYPE a[1] = {SYCON_TWO};
    SYCON_SCALAR_TYPE anorm = -SYCON_ONE;
    SYCON_SCALAR_TYPE rcond = SYCON_ZERO;
    SYCON_SCALAR_TYPE work[2] = {SYCON_ZERO, SYCON_ZERO};

    TEST_CASE(SYCON_LABEL ": negative anorm sets info=-6");
    SYCON_CALL(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, -6, SYCON_LABEL " invalid anorm info");
}

static void SYCON_TEST_ZERO_SIZE(void) {
    char uplo = 'U';
    int n = 0;
    int lda = 1;
    int ipiv[1] = {1};
    int iwork[1] = {0};
    int info = -77;
    SYCON_SCALAR_TYPE a[1] = {SYCON_ONE};
    SYCON_SCALAR_TYPE anorm = SYCON_ONE;
    SYCON_SCALAR_TYPE rcond = -SYCON_ONE;
    SYCON_SCALAR_TYPE work[2] = {SYCON_ZERO, SYCON_ZERO};

    TEST_CASE(SYCON_LABEL ": n=0 returns rcond=1");
    SYCON_CALL(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, 0, SYCON_LABEL " n=0 info");
    SYCON_ASSERT_REAL_EQ(rcond, SYCON_ONE, SYCON_LABEL " n=0 rcond");
}

static void SYCON_TEST_ZERO_ANORM(void) {
    char uplo = 'U';
    int n = 1;
    int lda = 1;
    int ipiv[1] = {1};
    int iwork[1] = {0};
    int info = -77;
    SYCON_SCALAR_TYPE a[1] = {SYCON_TWO};
    SYCON_SCALAR_TYPE anorm = SYCON_ZERO;
    SYCON_SCALAR_TYPE rcond = -SYCON_ONE;
    SYCON_SCALAR_TYPE work[2] = {SYCON_ZERO, SYCON_ZERO};

    TEST_CASE(SYCON_LABEL ": zero anorm returns rcond=0");
    SYCON_CALL(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, 0, SYCON_LABEL " zero anorm info");
    SYCON_ASSERT_REAL_EQ(rcond, SYCON_ZERO, SYCON_LABEL " zero anorm rcond");
}

static void SYCON_TEST_ONE_BY_ONE_RCOND(void) {
    char uplo = 'U';
    int n = 1;
    int lda = 1;
    int ipiv[1] = {1};
    int iwork[1] = {0};
    int info = -77;
    SYCON_SCALAR_TYPE a[1] = {SYCON_TWO};
    SYCON_SCALAR_TYPE anorm = SYCON_TWO;
    SYCON_SCALAR_TYPE rcond = SYCON_ZERO;
    SYCON_SCALAR_TYPE work[2] = {SYCON_ZERO, SYCON_ZERO};

    TEST_CASE(SYCON_LABEL ": 1x1 factorization reports rcond=1");
    SYCON_CALL(&uplo, &n, a, &lda, ipiv, &anorm, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, 0, SYCON_LABEL " 1x1 info");
    SYCON_ASSERT_REAL_EQ(rcond, SYCON_ONE, SYCON_LABEL " 1x1 rcond");
}

static void SYCON_RUN_REAL_TESTS(void) {
    TEST_SUITE(SYCON_LABEL " basic");
    SYCON_TEST_INVALID_UPLO();
    SYCON_TEST_INVALID_N();
    SYCON_TEST_INVALID_LDA();
    SYCON_TEST_INVALID_ANORM();
    SYCON_TEST_ZERO_SIZE();
    SYCON_TEST_ZERO_ANORM();
    SYCON_TEST_ONE_BY_ONE_RCOND();
}
