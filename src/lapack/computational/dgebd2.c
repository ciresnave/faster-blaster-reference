/* DGEBD2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dgebd2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dgebd2: no-underscore C alias for Fortran-convention dgebd2_ */
void dgebd2(int *info) {
    dgebd2_(info);
}
