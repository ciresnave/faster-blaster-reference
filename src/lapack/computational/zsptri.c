/* ZSPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zsptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zsptri: no-underscore C alias for Fortran-convention zsptri_ */
void zsptri(int *info) {
    zsptri_(info);
}
