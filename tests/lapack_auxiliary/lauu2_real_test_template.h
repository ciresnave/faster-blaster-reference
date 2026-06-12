#ifndef LAUU2_LABEL
#error "LAUU2_LABEL must be defined before including lauu2_real_test_template.h"
#endif

#ifndef LAUU2_SCALAR_TYPE
#error "LAUU2_SCALAR_TYPE must be defined before including lauu2_real_test_template.h"
#endif

#ifndef LAUU2_CALL
#error "LAUU2_CALL must be defined before including lauu2_real_test_template.h"
#endif

#ifndef LAUU2_VALUE
#error "LAUU2_VALUE must be defined before including lauu2_real_test_template.h"
#endif

#ifndef LAUU2_ASSERT_EQ
#error "LAUU2_ASSERT_EQ must be defined before including lauu2_real_test_template.h"
#endif

static void LAUU2_TEST_INVALID_UPLO(void) {
    char uplo = 'N';
    int n = 1;
    int lda = 1;
    int info = 123;
    LAUU2_SCALAR_TYPE a[1] = {LAUU2_VALUE(2.0)};

    TEST_CASE(LAUU2_LABEL ": invalid uplo sets info=-1");
    LAUU2_CALL(&uplo, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, -1, LAUU2_LABEL " invalid uplo info");
}

static void LAUU2_TEST_NEGATIVE_N(void) {
    char uplo = 'U';
    int n = -1;
    int lda = 1;
    int info = 123;
    LAUU2_SCALAR_TYPE a[1] = {LAUU2_VALUE(2.0)};

    TEST_CASE(LAUU2_LABEL ": negative n sets info=-2");
    LAUU2_CALL(&uplo, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, -2, LAUU2_LABEL " negative n info");
}

static void LAUU2_TEST_INVALID_LDA(void) {
    char uplo = 'U';
    int n = 2;
    int lda = 1;
    int info = 123;
    LAUU2_SCALAR_TYPE a[4] = {
        LAUU2_VALUE(2.0), LAUU2_VALUE(0.0),
        LAUU2_VALUE(1.0), LAUU2_VALUE(3.0)
    };

    TEST_CASE(LAUU2_LABEL ": invalid lda sets info=-4");
    LAUU2_CALL(&uplo, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, -4, LAUU2_LABEL " invalid lda info");
}

static void LAUU2_TEST_QUICK_RETURN(void) {
    char uplo = 'U';
    int n = 0;
    int lda = 1;
    int info = -77;
    LAUU2_SCALAR_TYPE a[1] = {LAUU2_VALUE(9.0)};

    TEST_CASE(LAUU2_LABEL ": n=0 quick return leaves matrix unchanged");
    LAUU2_CALL(&uplo, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, LAUU2_LABEL " quick return info");
    LAUU2_ASSERT_EQ(a[0], LAUU2_VALUE(9.0), LAUU2_LABEL " quick return matrix");
}

static void LAUU2_TEST_UPPER_2X2(void) {
    char uplo = 'U';
    int n = 2;
    int lda = 2;
    int info = -77;
    LAUU2_SCALAR_TYPE a[4] = {
        LAUU2_VALUE(2.0), LAUU2_VALUE(0.0),
        LAUU2_VALUE(1.0), LAUU2_VALUE(3.0)
    };

    TEST_CASE(LAUU2_LABEL ": upper 2x2 product matches U*U^T");
    LAUU2_CALL(&uplo, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, LAUU2_LABEL " upper info");
    LAUU2_ASSERT_EQ(a[0], LAUU2_VALUE(5.0), LAUU2_LABEL " upper (0,0)");
    LAUU2_ASSERT_EQ(a[2], LAUU2_VALUE(3.0), LAUU2_LABEL " upper (0,1)");
    LAUU2_ASSERT_EQ(a[3], LAUU2_VALUE(9.0), LAUU2_LABEL " upper (1,1)");
}

static void LAUU2_TEST_LOWER_2X2(void) {
    char uplo = 'L';
    int n = 2;
    int lda = 2;
    int info = -77;
    LAUU2_SCALAR_TYPE a[4] = {
        LAUU2_VALUE(2.0), LAUU2_VALUE(1.0),
        LAUU2_VALUE(0.0), LAUU2_VALUE(3.0)
    };

    TEST_CASE(LAUU2_LABEL ": lower 2x2 product matches L^T*L");
    LAUU2_CALL(&uplo, &n, a, &lda, &info);
    ASSERT_EQ_INT(info, 0, LAUU2_LABEL " lower info");
    LAUU2_ASSERT_EQ(a[0], LAUU2_VALUE(5.0), LAUU2_LABEL " lower (0,0)");
    LAUU2_ASSERT_EQ(a[1], LAUU2_VALUE(3.0), LAUU2_LABEL " lower (1,0)");
    LAUU2_ASSERT_EQ(a[3], LAUU2_VALUE(9.0), LAUU2_LABEL " lower (1,1)");
}

static void LAUU2_RUN_REAL_TESTS(void) {
    TEST_SUITE(LAUU2_LABEL " basic");
    LAUU2_TEST_INVALID_UPLO();
    LAUU2_TEST_NEGATIVE_N();
    LAUU2_TEST_INVALID_LDA();
    LAUU2_TEST_QUICK_RETURN();
    LAUU2_TEST_UPPER_2X2();
    LAUU2_TEST_LOWER_2X2();
}
