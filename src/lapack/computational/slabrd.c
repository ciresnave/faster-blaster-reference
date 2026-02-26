/* SLABRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void slabrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* slabrd: no-underscore C alias for Fortran-convention slabrd_ */
void slabrd(int *info) {
    slabrd_(info);
}
