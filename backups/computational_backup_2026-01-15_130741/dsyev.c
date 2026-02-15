#include <blas_reference.h>
#include <math.h>
#include <string.h>

/* DSYEV - Compute eigenvalues and optionally eigenvectors of symmetric matrix
   (double precision) JOBZ: 'N' eigenvalues only, 'V' eigenvalues and
   eigenvectors UPLO: 'U' upper, 'L' lower N: Matrix size A: Input matrix,
   overwritten with eigenvectors if JOBZ='V' LDA: Leading dimension of A W:
   Output eigenvalues WORK: Workspace LWORK: Workspace size INFO: Status
   (0=success, <0=bad param, >0=convergence failed)
 */
LAPACK_KERNEL void dsyev_(const char *jobz, const char *uplo, const int *n, double *A,
            const int *lda, double *W, double *work, const int *lwork,
            int *info) {
  *info = 0;
  int n_val = *n;
  int lda_val = *lda;
  int lwork_val = *lwork;

  /* Parameter validation */
  if (jobz[0] != 'N' && jobz[0] != 'V') {
    *info = -1;
    return;
  }
  if (uplo[0] != 'U' && uplo[0] != 'L') {
    *info = -2;
    return;
  }
  if (n_val < 0) {
    *info = -3;
    return;
  }
  if (lda_val < (n_val > 1 ? n_val : 1)) {
    *info = -5;
    return;
  }
  if (lwork_val < (3 * n_val - 1)) {
    *info = -8;
    return;
  }

  if (n_val == 0)
    return;
  if (n_val == 1) {
    W[0] = A[0];
    if (jobz[0] == 'V') {
      A[0] = 1.0;
    }
    return;
  }

  /* Allocate workspace: tau[n] for Householder, tridiag[n] for e, remaining for
   * DSTEQR */
  double *tau = work;
  double *e = work + n_val;
  double *work_steqr = work + 2 * n_val;
  int lwork_steqr = lwork_val - 2 * n_val;
  int info2;

  /* Step 1: Reduce to tridiagonal form using DSYTRD */
  dsytrd_(uplo, n, A, lda, W, e, tau, work_steqr, &lwork_steqr, &info2);
  if (info2 != 0) {
    *info = info2;
    return;
  }

  /* Step 2: Compute eigenvectors from Householder reflections if needed */
  if (jobz[0] == 'V') {
    dorgtr_(uplo, n, A, lda, tau, work_steqr, &lwork_steqr, &info2);
    if (info2 != 0) {
      *info = info2;
      return;
    }
  }

  /* Step 3: Solve tridiagonal eigenvalue problem using QR algorithm */
  char compz = (jobz[0] == 'V') ? 'V' : 'N';
  dsteqr_(&compz, n, W, e, A, lda, work_steqr, &info2);
  if (info2 != 0) {
    *info = info2;
    return;
  }
}

