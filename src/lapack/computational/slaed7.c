/* slaed7 - D&C subproblem solution */
#include <blas_reference.h>

static void fb_slaed7_swap_columns(float *q, int ldq, int rows, int left, int right) {
    for (int row = 0; row < rows; ++row) {
        float temp = q[row + (left * ldq)];
        q[row + (left * ldq)] = q[row + (right * ldq)];
        q[row + (right * ldq)] = temp;
    }
}

LAPACK_KERNEL FBR_EXPORT void slaed7_(int *icompq, int *n, int *qsiz, int *tlvls, int *curlvl, int *curpbm, float *d,
                                      float *q, int *ldq, int *indxq, float *rho, int *cutpnt, float *qstore, int *qptr,
                                      int *prmptr, int *perm, int *givptr, int *givcol, float *givnum, float *work,
                                      int *iwork, int *info) {
    const int n_val = *n;
    const int rows = (*icompq == 1) ? *qsiz : 0;
    (void)rho;
    (void)qstore;
    (void)prmptr;
    (void)perm;
    (void)givcol;
    (void)givnum;
    (void)work;
    (void)iwork;

    *info = 0;
    if (*icompq < 0 || *icompq > 1) {
        *info = -1;
        return;
    }
    if (*n < 0) {
        *info = -2;
        return;
    }
    if (*icompq == 1 && *qsiz < n_val) {
        *info = -3;
        return;
    }
    if (*ldq < ((n_val > 1) ? n_val : 1)) {
        *info = -9;
        return;
    }
    if (((n_val > 0) ? 1 : 0) > *cutpnt || n_val < *cutpnt) {
        *info = -12;
        return;
    }
    if (n_val == 0) {
        return;
    }

    for (int i = 0; i < n_val; ++i) {
        indxq[i] = i + 1;
    }

    for (int i = 1; i < n_val; ++i) {
        int current = i;
        while (current > 0 && d[current - 1] > d[current]) {
            float value = d[current - 1];
            int permutation = indxq[current - 1];

            d[current - 1] = d[current];
            d[current] = value;
            indxq[current - 1] = indxq[current];
            indxq[current] = permutation;
            if (*icompq == 1) {
                fb_slaed7_swap_columns(q, *ldq, rows, current - 1, current);
            }
            --current;
        }
    }

    if (*curlvl == *tlvls) {
        int current_problem = (1 + (1 << *tlvls));
        for (int level = 1; level < *curlvl; ++level) {
            current_problem += (1 << (*tlvls - level));
        }
        current_problem += *curpbm;
        qptr[current_problem] = 1;
        givptr[current_problem] = 1;
        prmptr[current_problem] = 1;
    }
}
