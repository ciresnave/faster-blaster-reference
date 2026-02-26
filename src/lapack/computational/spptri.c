/* SPPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void spptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* spptri: no-underscore C alias for Fortran-convention spptri_ */
void spptri(int *info) {
    spptri_(info);
}
