/* CTPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ctptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ctptri: no-underscore C alias for Fortran-convention ctptri_ */
void ctptri(int *info) {
    ctptri_(info);
}
