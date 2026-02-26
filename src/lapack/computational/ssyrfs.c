/* SSYRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ssyrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ssyrfs: no-underscore C alias for Fortran-convention ssyrfs_ */
void ssyrfs(int *info) {
    ssyrfs_(info);
}
