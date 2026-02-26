/* CSYRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void csyrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* csyrfs: no-underscore C alias for Fortran-convention csyrfs_ */
void csyrfs(int *info) {
    csyrfs_(info);
}
