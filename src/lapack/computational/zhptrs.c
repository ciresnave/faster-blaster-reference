/* ZHPTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zhptrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zhptrs: no-underscore C alias for Fortran-convention zhptrs_ */
void zhptrs(int *info) {
    zhptrs_(info);
}
