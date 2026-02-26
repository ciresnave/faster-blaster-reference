/* ZHEGST: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zhegst_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zhegst: no-underscore C alias for Fortran-convention zhegst_ */
void zhegst(int *info) {
    zhegst_(info);
}
