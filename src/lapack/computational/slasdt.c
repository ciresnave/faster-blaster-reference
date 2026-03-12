/* SVD binary tree */
#include <blas_reference.h>
LAPACK_KERNEL FBR_EXPORT void slasdt_(int *n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr,
             int *msub) {
  int n_val = *n;
  int i;

  *lvl = 0;
  if (n_val <= 1) {
    *lnode = 1;
    return;
  }

  /* Build binary tree for D&C partitioning */
  /* Simplified: compute tree levels for balanced split */
  int temp = n_val;
  while (temp > 1) {
    (*lvl)++;
    temp = temp / 2;
  }

  /* Initialize node counters */
  *lnode = 2 * n_val - 1; /* Full binary tree has 2n-1 nodes */

  /* Set partition sizes */
  for (i = 0; i < n_val; i++) {
    ndiml[i] = i / 2;         /* Left subtree size */
    ndimr[i] = n_val - i - 1; /* Right subtree size */
  }
}

/* slasdt: no-underscore C alias for Fortran-convention slasdt_ */
FBR_EXPORT void slasdt(int *n, int *lvl, int *lnode, int *inode, int *ndiml, int *ndimr,
             int *msub) {
    slasdt_(n, lvl, lnode, inode, ndiml, ndimr, msub);
}
