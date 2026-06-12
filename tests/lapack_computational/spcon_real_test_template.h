#ifndef SPCON_LABEL
#error "SPCON_LABEL must be defined before including spcon_real_test_template.h"
#endif

#ifndef SPCON_SCALAR_TYPE
#error "SPCON_SCALAR_TYPE must be defined before including spcon_real_test_template.h"
#endif

#ifndef SPCON_CALL
#error "SPCON_CALL must be defined before including spcon_real_test_template.h"
#endif

#ifndef SPCON_ZERO
#error "SPCON_ZERO must be defined before including spcon_real_test_template.h"
#endif

#ifndef SPCON_ONE
#error "SPCON_ONE must be defined before including spcon_real_test_template.h"
#endif

#ifndef SPCON_TWO
#error "SPCON_TWO must be defined before including spcon_real_test_template.h"
#endif

#ifndef SPCON_ASSERT_REAL_EQ
#error "SPCON_ASSERT_REAL_EQ must be defined before including spcon_real_test_template.h"
#endif

static void SPCON_TEST_INVALID_UPLO(void) {
    char uplo = 'X';
    int n = 1;
    int ipiv[1] = {1};
    int iwork[1] = {0};
    int info = 123;
    SPCON_SCALAR_TYPE ap[1] = {SPCON_ONE};
    SPCON_SCALAR_TYPE anorm = SPCON_ONE;
    SPCON_SCALAR_TYPE rcond = SPCON_ZERO;
    SPCON_SCALAR_TYPE work[2] = {SPCON_ZERO, SPCON_ZERO};

    TEST_CASE(SPCON_LABEL ": invalid uplo sets info=-1");
    SPCON_CALL(&uplo, &n, ap, ipiv, &anorm, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, -1, SPCON_LABEL " invalid uplo info");
}

static void SPCON_TEST_INVALID_N(void) {
    char uplo = 'U';
    int n = -1;
    int ipiv[1] = {1};
    int iwork[1] = {0};
    int info = 123;
    SPCON_SCALAR_TYPE ap[1] = {SPCON_ONE};
    SPCON_SCALAR_TYPE anorm = SPCON_ONE;
    SPCON_SCALAR_TYPE rcond = SPCON_ZERO;
    SPCON_SCALAR_TYPE work[2] = {SPCON_ZERO, SPCON_ZERO};

    TEST_CASE(SPCON_LABEL ": invalid n sets info=-2");
    SPCON_CALL(&uplo, &n, ap, ipiv, &anorm, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, -2, SPCON_LABEL " invalid n info");
}

static void SPCON_TEST_INVALID_ANORM(void) {
    char uplo = 'U';
    int n = 1;
    int ipiv[1] = {1};
    int iwork[1] = {0};
    int info = 123;
    SPCON_SCALAR_TYPE ap[1] = {SPCON_ONE};
    SPCON_SCALAR_TYPE anorm = -SPCON_ONE;
    SPCON_SCALAR_TYPE rcond = SPCON_ZERO;
    SPCON_SCALAR_TYPE work[2] = {SPCON_ZERO, SPCON_ZERO};

    TEST_CASE(SPCON_LABEL ": negative anorm sets info=-5");
    SPCON_CALL(&uplo, &n, ap, ipiv, &anorm, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, -5, SPCON_LABEL " invalid anorm info");
}

static void SPCON_TEST_ZERO_SIZE(void) {
    char uplo = 'U';
    int n = 0;
    int ipiv[1] = {1};
    int iwork[1] = {0};
    int info = -77;
    SPCON_SCALAR_TYPE ap[1] = {SPCON_ONE};
    SPCON_SCALAR_TYPE anorm = SPCON_ONE;
    SPCON_SCALAR_TYPE rcond = -SPCON_ONE;
    SPCON_SCALAR_TYPE work[2] = {SPCON_ONE, SPCON_ONE};

    TEST_CASE(SPCON_LABEL ": n=0 returns rcond=1");
    SPCON_CALL(&uplo, &n, ap, ipiv, &anorm, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, 0, SPCON_LABEL " n=0 info");
    SPCON_ASSERT_REAL_EQ(rcond, SPCON_ONE, SPCON_LABEL " n=0 rcond");
}

static void SPCON_TEST_ZERO_ANORM(void) {
    char uplo = 'U';
    int n = 1;
    int ipiv[1] = {1};
    int iwork[1] = {0};
    int info = -77;
    SPCON_SCALAR_TYPE ap[1] = {SPCON_ONE};
    SPCON_SCALAR_TYPE anorm = SPCON_ZERO;
    SPCON_SCALAR_TYPE rcond = -SPCON_ONE;
    SPCON_SCALAR_TYPE work[2] = {SPCON_ZERO, SPCON_ZERO};

    TEST_CASE(SPCON_LABEL ": zero anorm returns rcond=0");
    SPCON_CALL(&uplo, &n, ap, ipiv, &anorm, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, 0, SPCON_LABEL " zero anorm info");
    SPCON_ASSERT_REAL_EQ(rcond, SPCON_ZERO, SPCON_LABEL " zero anorm rcond");
}

static void SPCON_TEST_ONE_BY_ONE_RCOND(void) {
    char uplo = 'U';
    int n = 1;
    int ipiv[1] = {1};
    int iwork[1] = {0};
    int info = -77;
    SPCON_SCALAR_TYPE ap[1] = {SPCON_TWO};
    SPCON_SCALAR_TYPE anorm = SPCON_TWO;
    SPCON_SCALAR_TYPE rcond = SPCON_ZERO;
    SPCON_SCALAR_TYPE work[2] = {SPCON_ZERO, SPCON_ZERO};

    TEST_CASE(SPCON_LABEL ": 1x1 packed factorization reports rcond=1");
    SPCON_CALL(&uplo, &n, ap, ipiv, &anorm, &rcond, work, iwork, &info);
    ASSERT_EQ_INT(info, 0, SPCON_LABEL " 1x1 info");
    SPCON_ASSERT_REAL_EQ(rcond, SPCON_ONE, SPCON_LABEL " 1x1 rcond");
}

static void SPCON_RUN_REAL_TESTS(void) {
    TEST_SUITE(SPCON_LABEL " basic");
    SPCON_TEST_INVALID_UPLO();
    SPCON_TEST_INVALID_N();
    SPCON_TEST_INVALID_ANORM();
    SPCON_TEST_ZERO_SIZE();
    SPCON_TEST_ZERO_ANORM();
    SPCON_TEST_ONE_BY_ONE_RCOND();
}
