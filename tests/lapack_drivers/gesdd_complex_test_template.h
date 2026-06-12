#include "../test_common.h"

#ifndef GESDD_LABEL
#error "GESDD_LABEL must be defined before including gesdd_complex_test_template.h"
#endif

#ifndef GESDD_REAL_TYPE
#error "GESDD_REAL_TYPE must be defined before including gesdd_complex_test_template.h"
#endif

#ifndef GESDD_COMPLEX_TYPE
#error "GESDD_COMPLEX_TYPE must be defined before including gesdd_complex_test_template.h"
#endif

#ifndef GESDD_CALL
#error "GESDD_CALL must be defined before including gesdd_complex_test_template.h"
#endif

#ifndef GESDD_VALUE
#error "GESDD_VALUE must be defined before including gesdd_complex_test_template.h"
#endif

#ifndef GESDD_QUERY_VALUE
#error "GESDD_QUERY_VALUE must be defined before including gesdd_complex_test_template.h"
#endif

#ifndef GESDD_ASSERT_REAL_EQ
#error "GESDD_ASSERT_REAL_EQ must be defined before including gesdd_complex_test_template.h"
#endif

static void GESDD_TEST_INVALID_JOBZ(void) {
    char jobz = 'X';
    int m = 1;
    int n = 1;
    int lda = 1;
    int ldu = 1;
    int ldvt = 1;
    GESDD_COMPLEX_TYPE a[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_REAL_TYPE s[1] = {0};
    GESDD_COMPLEX_TYPE u[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_COMPLEX_TYPE vt[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_COMPLEX_TYPE work[8] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_REAL_TYPE rwork[8] = {0};
    int iwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(GESDD_LABEL ": invalid jobz is rejected");
    GESDD_CALL(&jobz, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, iwork, &info);
    ASSERT_EQ_INT(info, -1, GESDD_LABEL " should reject invalid jobz with info=-1");
}

static void GESDD_TEST_INVALID_M(void) {
    char jobz = 'N';
    int m = -1;
    int n = 1;
    int lda = 1;
    int ldu = 1;
    int ldvt = 1;
    GESDD_COMPLEX_TYPE a[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_REAL_TYPE s[1] = {0};
    GESDD_COMPLEX_TYPE u[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_COMPLEX_TYPE vt[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_COMPLEX_TYPE work[8] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_REAL_TYPE rwork[8] = {0};
    int iwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(GESDD_LABEL ": negative m is rejected");
    GESDD_CALL(&jobz, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, iwork, &info);
    ASSERT_EQ_INT(info, -2, GESDD_LABEL " should reject negative m with info=-2");
}

static void GESDD_TEST_INVALID_N(void) {
    char jobz = 'N';
    int m = 1;
    int n = -1;
    int lda = 1;
    int ldu = 1;
    int ldvt = 1;
    GESDD_COMPLEX_TYPE a[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_REAL_TYPE s[1] = {0};
    GESDD_COMPLEX_TYPE u[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_COMPLEX_TYPE vt[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_COMPLEX_TYPE work[8] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_REAL_TYPE rwork[8] = {0};
    int iwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(GESDD_LABEL ": negative n is rejected");
    GESDD_CALL(&jobz, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, iwork, &info);
    ASSERT_EQ_INT(info, -3, GESDD_LABEL " should reject negative n with info=-3");
}

static void GESDD_TEST_INVALID_LDA(void) {
    char jobz = 'N';
    int m = 2;
    int n = 1;
    int lda = 1;
    int ldu = 1;
    int ldvt = 1;
    GESDD_COMPLEX_TYPE a[2] = {GESDD_VALUE(0.0, 0.0), GESDD_VALUE(0.0, 0.0)};
    GESDD_REAL_TYPE s[1] = {0};
    GESDD_COMPLEX_TYPE u[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_COMPLEX_TYPE vt[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_COMPLEX_TYPE work[8] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_REAL_TYPE rwork[8] = {0};
    int iwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(GESDD_LABEL ": short lda is rejected");
    GESDD_CALL(&jobz, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, iwork, &info);
    ASSERT_EQ_INT(info, -5, GESDD_LABEL " should reject short lda with info=-5");
}

static void GESDD_TEST_INVALID_LWORK(void) {
    char jobz = 'N';
    int m = 1;
    int n = 1;
    int lda = 1;
    int ldu = 1;
    int ldvt = 1;
    GESDD_COMPLEX_TYPE a[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_REAL_TYPE s[1] = {0};
    GESDD_COMPLEX_TYPE u[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_COMPLEX_TYPE vt[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_COMPLEX_TYPE work[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_REAL_TYPE rwork[8] = {0};
    int iwork[8] = {0};
    int lwork = 0;
    int info = 0;

    TEST_CASE(GESDD_LABEL ": short lwork is rejected");
    GESDD_CALL(&jobz, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, iwork, &info);
    ASSERT_EQ_INT(info, -12, GESDD_LABEL " should reject short lwork with info=-12");
}

static void GESDD_TEST_WORKSPACE_QUERY(void) {
    char jobz = 'N';
    int m = 2;
    int n = 2;
    int lda = 2;
    int ldu = 1;
    int ldvt = 1;
    GESDD_COMPLEX_TYPE a[4] = {
        GESDD_VALUE(0.0, 0.0), GESDD_VALUE(0.0, 0.0),
        GESDD_VALUE(0.0, 0.0), GESDD_VALUE(0.0, 0.0)
    };
    GESDD_REAL_TYPE s[2] = {0};
    GESDD_COMPLEX_TYPE u[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_COMPLEX_TYPE vt[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_COMPLEX_TYPE work[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_REAL_TYPE rwork[8] = {0};
    int iwork[8] = {0};
    int lwork = -1;
    int info = 0;

    TEST_CASE(GESDD_LABEL ": workspace query reports positive sizes");
    GESDD_CALL(&jobz, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, iwork, &info);
    ASSERT_EQ_INT(info, 0, GESDD_LABEL " workspace query should succeed");
    ASSERT_TRUE(GESDD_QUERY_VALUE(work) > (GESDD_REAL_TYPE)0, "workspace query should return a positive size");
}

static void GESDD_TEST_ZERO_SIZE(void) {
    char jobz = 'N';
    int m = 0;
    int n = 0;
    int lda = 1;
    int ldu = 1;
    int ldvt = 1;
    GESDD_COMPLEX_TYPE a[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_REAL_TYPE s[1] = {(GESDD_REAL_TYPE)-1};
    GESDD_COMPLEX_TYPE u[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_COMPLEX_TYPE vt[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_COMPLEX_TYPE work[8] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_REAL_TYPE rwork[8] = {0};
    int iwork[8] = {0};
    int lwork = 8;
    int info = 0;

    TEST_CASE(GESDD_LABEL ": zero-size quick return succeeds");
    GESDD_CALL(&jobz, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, iwork, &info);
    ASSERT_EQ_INT(info, 0, GESDD_LABEL " zero-size case should succeed");
    GESDD_ASSERT_REAL_EQ(s[0], (GESDD_REAL_TYPE)-1, 1e-6);
}

static void GESDD_TEST_DIAGONAL_SINGULAR_VALUES(void) {
    char jobz = 'N';
    int m = 2;
    int n = 2;
    int lda = 2;
    int ldu = 1;
    int ldvt = 1;
    GESDD_COMPLEX_TYPE a[4] = {
        GESDD_VALUE(3.0, 0.0), GESDD_VALUE(0.0, 0.0),
        GESDD_VALUE(0.0, 0.0), GESDD_VALUE(2.0, 0.0)
    };
    GESDD_REAL_TYPE s[2] = {0, 0};
    GESDD_COMPLEX_TYPE u[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_COMPLEX_TYPE vt[1] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_COMPLEX_TYPE work[64] = {GESDD_VALUE(0.0, 0.0)};
    GESDD_REAL_TYPE rwork[16] = {0};
    int iwork[16] = {0};
    int lwork = 64;
    int info = 0;

    TEST_CASE(GESDD_LABEL ": diagonal 2x2 matrix yields expected singular values");
    GESDD_CALL(&jobz, &m, &n, a, &lda, s, u, &ldu, vt, &ldvt, work, &lwork, rwork, iwork, &info);
    ASSERT_EQ_INT(info, 0, GESDD_LABEL " diagonal 2x2 gesdd should succeed");
    GESDD_ASSERT_REAL_EQ(s[0], (GESDD_REAL_TYPE)3.0, 1e-4);
    GESDD_ASSERT_REAL_EQ(s[1], (GESDD_REAL_TYPE)2.0, 1e-4);
}

static void GESDD_RUN_COMPLEX_TESTS(void) {
    TEST_SUITE(GESDD_LABEL " basic");
    GESDD_TEST_INVALID_JOBZ();
    GESDD_TEST_INVALID_M();
    GESDD_TEST_INVALID_N();
    GESDD_TEST_INVALID_LDA();
    GESDD_TEST_INVALID_LWORK();
    GESDD_TEST_WORKSPACE_QUERY();
    GESDD_TEST_ZERO_SIZE();
    GESDD_TEST_DIAGONAL_SINGULAR_VALUES();
}
