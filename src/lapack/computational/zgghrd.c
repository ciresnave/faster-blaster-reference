/* ZGGHRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zgghrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zgghrd: no-underscore C alias for Fortran-convention zgghrd_ */
void zgghrd(int *info) {
    zgghrd_(info);
}
