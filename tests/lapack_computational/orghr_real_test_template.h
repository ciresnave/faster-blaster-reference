#ifndef ORGHR_LABEL
#error "ORGHR_LABEL must be defined before including orghr_real_test_template.h"
#endif

#ifndef ORGHR_SCALAR_TYPE
#error "ORGHR_SCALAR_TYPE must be defined before including orghr_real_test_template.h"
#endif

#ifndef ORGHR_CALL
#error "ORGHR_CALL must be defined before including orghr_real_test_template.h"
#endif

#ifndef ORGHR_ZERO
#error "ORGHR_ZERO must be defined before including orghr_real_test_template.h"
#endif

#ifndef ORGHR_ONE
#error "ORGHR_ONE must be defined before including orghr_real_test_template.h"
#endif

#ifndef ORGHR_SENTINEL
#error "ORGHR_SENTINEL must be defined before including orghr_real_test_template.h"
#endif

#ifndef ORGHR_ASSERT_EQ
#error "ORGHR_ASSERT_EQ must be defined before including orghr_real_test_template.h"
#endif

static void orghr_build_expected_q(ORGHR_SCALAR_TYPE tau0, ORGHR_SCALAR_TYPE v2, ORGHR_SCALAR_TYPE *q) {
    for (int col = 0; col < 3; ++col) {
        for (int row = 0; row < 3; ++row) {
            q[row + col * 3] = (row == col) ? ORGHR_ONE : ORGHR_ZERO;
        }
    }

    const ORGHR_SCALAR_TYPE v[2] = {ORGHR_ONE, v2};
    for (int col = 0; col < 2; ++col) {
        for (int row = 0; row < 2; ++row) {
            q[(row + 1) + (col + 1) * 3] -= tau0 * v[row] * v[col];
        }
    }
}

static void ORGHR_TEST_INVALID_N(void) {
    int n = -1;
    int ilo = 1;
    int ihi = 0;
    int lda = 1;
    int lwork = 1;
    int info = 123;
    ORGHR_SCALAR_TYPE a[1] = {ORGHR_ZERO};
    ORGHR_SCALAR_TYPE tau[1] = {ORGHR_ONE};
    ORGHR_SCALAR_TYPE work[1] = {ORGHR_ZERO};

    TEST_CASE(ORGHR_LABEL ": invalid n sets info=-1");
    ORGHR_CALL(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, -1, ORGHR_LABEL " invalid n info");
}

static void ORGHR_TEST_INVALID_ILO(void) {
    int n = 3;
    int ilo = 0;
    int ihi = 3;
    int lda = 3;
    int lwork = 3;
    int info = 123;
    ORGHR_SCALAR_TYPE a[9] = {ORGHR_ZERO};
    ORGHR_SCALAR_TYPE tau[2] = {ORGHR_ZERO, ORGHR_ZERO};
    ORGHR_SCALAR_TYPE work[3] = {ORGHR_ZERO, ORGHR_ZERO, ORGHR_ZERO};

    TEST_CASE(ORGHR_LABEL ": invalid ilo sets info=-2");
    ORGHR_CALL(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, -2, ORGHR_LABEL " invalid ilo info");
}

static void ORGHR_TEST_INVALID_IHI(void) {
    int n = 3;
    int ilo = 2;
    int ihi = 4;
    int lda = 3;
    int lwork = 3;
    int info = 123;
    ORGHR_SCALAR_TYPE a[9] = {ORGHR_ZERO};
    ORGHR_SCALAR_TYPE tau[2] = {ORGHR_ZERO, ORGHR_ZERO};
    ORGHR_SCALAR_TYPE work[3] = {ORGHR_ZERO, ORGHR_ZERO, ORGHR_ZERO};

    TEST_CASE(ORGHR_LABEL ": invalid ihi sets info=-3");
    ORGHR_CALL(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, -3, ORGHR_LABEL " invalid ihi info");
}

static void ORGHR_TEST_INVALID_LDA(void) {
    int n = 3;
    int ilo = 1;
    int ihi = 3;
    int lda = 2;
    int lwork = 3;
    int info = 123;
    ORGHR_SCALAR_TYPE a[6] = {ORGHR_ZERO, ORGHR_ZERO, ORGHR_ZERO, ORGHR_ZERO, ORGHR_ZERO, ORGHR_ZERO};
    ORGHR_SCALAR_TYPE tau[2] = {ORGHR_ZERO, ORGHR_ZERO};
    ORGHR_SCALAR_TYPE work[3] = {ORGHR_ZERO, ORGHR_ZERO, ORGHR_ZERO};

    TEST_CASE(ORGHR_LABEL ": invalid lda sets info=-5");
    ORGHR_CALL(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, -5, ORGHR_LABEL " invalid lda info");
}

static void ORGHR_TEST_INVALID_LWORK(void) {
    int n = 3;
    int ilo = 1;
    int ihi = 3;
    int lda = 3;
    int lwork = 2;
    int info = 123;
    ORGHR_SCALAR_TYPE a[9] = {ORGHR_ZERO};
    ORGHR_SCALAR_TYPE tau[2] = {ORGHR_ZERO, ORGHR_ZERO};
    ORGHR_SCALAR_TYPE work[2] = {ORGHR_ZERO, ORGHR_ZERO};

    TEST_CASE(ORGHR_LABEL ": invalid lwork sets info=-8");
    ORGHR_CALL(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, -8, ORGHR_LABEL " invalid lwork info");
}

static void ORGHR_TEST_WORK_QUERY(void) {
    int n = 3;
    int ilo = 1;
    int ihi = 3;
    int lda = 3;
    int lwork = -1;
    int info = -77;
    ORGHR_SCALAR_TYPE a[9] = {ORGHR_ZERO};
    ORGHR_SCALAR_TYPE tau[2] = {(ORGHR_SCALAR_TYPE)1.6, ORGHR_ZERO};
    ORGHR_SCALAR_TYPE work[1] = {ORGHR_ZERO};

    TEST_CASE(ORGHR_LABEL ": workspace query reports required size");
    ORGHR_CALL(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, ORGHR_LABEL " workspace query info");
    ORGHR_ASSERT_EQ(work[0], (ORGHR_SCALAR_TYPE)3.0, ORGHR_LABEL " workspace query size");
}

static void ORGHR_TEST_ZERO_SIZE_QUICK_RETURN(void) {
    int n = 0;
    int ilo = 1;
    int ihi = 0;
    int lda = 1;
    int lwork = 1;
    int info = -77;
    ORGHR_SCALAR_TYPE a[1] = {ORGHR_SENTINEL};
    ORGHR_SCALAR_TYPE tau[1] = {ORGHR_SENTINEL};
    ORGHR_SCALAR_TYPE work[1] = {ORGHR_SENTINEL};

    TEST_CASE(ORGHR_LABEL ": n=0 quick return preserves matrix and reports workspace");
    ORGHR_CALL(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);
    ASSERT_EQ_INT(info, 0, ORGHR_LABEL " n=0 info");
    ORGHR_ASSERT_EQ(a[0], ORGHR_SENTINEL, ORGHR_LABEL " n=0 preserves A");
    ORGHR_ASSERT_EQ(tau[0], ORGHR_SENTINEL, ORGHR_LABEL " n=0 preserves tau");
    ORGHR_ASSERT_EQ(work[0], ORGHR_ONE, ORGHR_LABEL " n=0 workspace");
}

static void ORGHR_TEST_SINGLE_REFLECTOR_Q(void) {
    int n = 3;
    int ilo = 1;
    int ihi = 3;
    int lda = 3;
    int lwork = 3;
    int info = -77;
    ORGHR_SCALAR_TYPE a[9] = {
        ORGHR_ZERO, ORGHR_ZERO, (ORGHR_SCALAR_TYPE)-0.5,
        ORGHR_ZERO, ORGHR_ZERO, ORGHR_ZERO,
        ORGHR_ZERO, ORGHR_ZERO, ORGHR_ZERO
    };
    ORGHR_SCALAR_TYPE tau[2] = {(ORGHR_SCALAR_TYPE)1.6, ORGHR_ZERO};
    ORGHR_SCALAR_TYPE work[3] = {ORGHR_ZERO, ORGHR_ZERO, ORGHR_ZERO};
    ORGHR_SCALAR_TYPE expected[9];

    TEST_CASE(ORGHR_LABEL ": builds explicit orthogonal matrix from one reflector");
    orghr_build_expected_q(tau[0], a[2], expected);
    ORGHR_CALL(&n, &ilo, &ihi, a, &lda, tau, work, &lwork, &info);

    ASSERT_EQ_INT(info, 0, ORGHR_LABEL " reflector case info");
    for (int idx = 0; idx < 9; ++idx) {
        ORGHR_ASSERT_EQ(a[idx], expected[idx], ORGHR_LABEL " reflector matrix entry");
    }
}

static void ORGHR_RUN_REAL_TESTS(void) {
    TEST_SUITE(ORGHR_LABEL " basic");
    ORGHR_TEST_INVALID_N();
    ORGHR_TEST_INVALID_ILO();
    ORGHR_TEST_INVALID_IHI();
    ORGHR_TEST_INVALID_LDA();
    ORGHR_TEST_INVALID_LWORK();
    ORGHR_TEST_WORK_QUERY();
    ORGHR_TEST_ZERO_SIZE_QUICK_RETURN();
    ORGHR_TEST_SINGLE_REFLECTOR_Q();
}
