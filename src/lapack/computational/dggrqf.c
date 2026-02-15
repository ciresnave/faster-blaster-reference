/* dggrqf - Generalized RQ factorization (double)
 * Computes RQ factorization of matrix pair (A, B): A = R*Q, B = Z*T*Q */
#include <blas_reference.h>
#include "../../../include/blas_attributes.h"
#include <math.h>
#include <stdlib.h>

extern void dgerqf_(int *, int *, double *, int *, double *, double *, int *,
                    int *);
extern void dormrq_(char *, char *, int *, int *, int *, double *, int *,
                    double *, double *, int *, double *, int *, int *);

LAPACK_KERNEL void dggrqf_(const int *m, const int *p, const int *n, double *a,
             const int *lda, double *taua, double *b, const int *ldb,
             double *taub, double *work, const int *lwork, int *info) {
  *info = 0;

  /* Validate parameters */
  if (*m < 0) {
    *info = -1;
    return;
  }
  if (*p < 0) {
    *info = -2;
    return;
  }
  if (*n < 0) {
    *info = -3;
    return;
  }
  if (*lda < *m) {
    *info = -5;
    return;
  }
  if (*ldb < *p) {
    *info = -8;
    return;
  }

  /* Workspace query */
  if (*lwork == -1) {
    int lwork_rq = (*n > 0) ? *n : 1;
    work[0] = (double)(lwork_rq + *p);
    return;
  }

  if (*m == 0 || *p == 0 || *n == 0)
    return;

  /* Step 1: RQ factorization of A: A = R*Q */
  int lwork_rq = *lwork;
  dgerqf_((int *)m, (int *)n, a, (int *)lda, taua, work, &lwork_rq, info);
  if (*info != 0)
    return;

  /* Step 2: Update B := B*Q' */
  if (*p > 0 && *n > 0) {
    int k = (*m < *n) ? *m : *n;
    char side = 'R';
    char trans = 'T';
    int lwork_orm = *lwork - k;
    if (lwork_orm < 1)
      lwork_orm = 1;

    dormrq_(&side, &trans, (int *)p, (int *)n, &k, a, (int *)lda, taua, b,
            (int *)ldb, &work[k], &lwork_orm, info);
    if (*info != 0)
      return;
  }

  /* Step 3: RQ factorization of updated B */
  lwork_rq = *lwork;
  dgerqf_((int *)p, (int *)n, b, (int *)ldb, taub, work, &lwork_rq, info);
}

