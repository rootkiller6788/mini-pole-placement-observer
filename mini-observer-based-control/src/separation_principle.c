/**
 * @file separation_principle.c
 * @brief Separation Principle verification and analysis
 * @module mini-observer-based-control
 *
 * Knowledge: L1-L6. Refs: Luenberger(1964), Anderson&Moore(1990).
 */
#include "separation_principle.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static void sp_copy(const double *s, double *d, int n) {
    for(int i=0;i<n;i++) d[i]=s[i];
}

/* Build error-coordinate system */
int sp_build_error_system(const ObserverBasedController *obc,
                           ErrorCoordinateSystem *sys) {
    if(!obc||!sys) return -1;
    int n=obc->n, n2=n*n;
    sp_copy(obc->A, sys->A11, n2);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++)
        for(int k=0;k<obc->m;k++) sys->A11[i*n+j]-=obc->B[i*obc->m+k]*obc->K[k*n+j];
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){
        double s=0; for(int k=0;k<obc->m;k++) s+=obc->B[i*obc->m+k]*obc->K[k*n+j];
        sys->A12[i*n+j]=s;
    }
    sp_copy(obc->A, sys->A22, n2);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++)
        for(int k=0;k<obc->p;k++) sys->A22[i*n+j]-=obc->L[i*obc->p+k]*obc->C[k*n+j];
    sys->n=n;
    return 0;
}

/* Verify separation principle */
SeparationResult* sp_verify(const ObserverBasedController *obc) {
    if(!obc) return NULL;
    int n=obc->n;
    SeparationResult *r=(SeparationResult*)malloc(sizeof(SeparationResult));
    if(!r) return NULL;
    r->n=n;
    r->fb_eig_re=(double*)malloc((size_t)n*sizeof(double));
    r->fb_eig_im=(double*)malloc((size_t)n*sizeof(double));
    r->ob_eig_re=(double*)malloc((size_t)n*sizeof(double));
    r->ob_eig_im=(double*)malloc((size_t)n*sizeof(double));
    r->cl_eig_re=(double*)malloc((size_t)(2*n)*sizeof(double));
    r->cl_eig_im=(double*)malloc((size_t)(2*n)*sizeof(double));
    if(!r->fb_eig_re||!r->fb_eig_im||!r->ob_eig_re||!r->ob_eig_im||
       !r->cl_eig_re||!r->cl_eig_im){sp_free_result(r);return NULL;}
    int n2=n*n;
    double *Afb=(double*)malloc((size_t)n2*sizeof(double));
    if(Afb){
        sp_copy(obc->A,Afb,n2);
        for(int i=0;i<n;i++) for(int j=0;j<n;j++)
            for(int k=0;k<obc->m;k++) Afb[i*n+j]-=obc->B[i*obc->m+k]*obc->K[k*n+j];
        obc_eigenvalues(Afb,n,r->fb_eig_re,r->fb_eig_im,200); free(Afb);
    }
    obc_observer_eigenvalues(obc,r->ob_eig_re,r->ob_eig_im);
    obc_closed_loop_eigenvalues(obc,r->cl_eig_re,r->cl_eig_im);
    double max_err=0.0;
    for(int i=0;i<2*n;i++){
        double md=1e100;
        for(int j=0;j<n;j++){
            double dr=r->cl_eig_re[i]-r->fb_eig_re[j];
            double di=r->cl_eig_im[i]-r->fb_eig_im[j];
            double d=sqrt(dr*dr+di*di); if(d<md) md=d;
        }
        for(int j=0;j<n;j++){
            double dr=r->cl_eig_re[i]-r->ob_eig_re[j];
            double di=r->cl_eig_im[i]-r->ob_eig_im[j];
            double d=sqrt(dr*dr+di*di); if(d<md) md=d;
        }
        if(md>max_err) max_err=md;
    }
    r->separation_error=max_err; r->separation_holds=(max_err<1e-6)?1:0;
    return r;
}

void sp_free_result(SeparationResult *r) {
    if(!r) return;
    free(r->fb_eig_re);free(r->fb_eig_im);
    free(r->ob_eig_re);free(r->ob_eig_im);
    free(r->cl_eig_re);free(r->cl_eig_im); free(r);
}

/* Certainty equivalence */
int sp_check_certainty_equivalence(const ObserverBasedController *obc,
                                    const double *x, const double *x_hat,
                                    double tol) {
    if(!obc||!x||!x_hat) return 0;
    int n=obc->n,m=obc->m;
    double *ut=(double*)malloc((size_t)m*sizeof(double));
    double *ue=(double*)malloc((size_t)m*sizeof(double));
    if(!ut||!ue){free(ut);free(ue);return 0;}
    for(int i=0;i<m;i++){double s=0;for(int j=0;j<n;j++)s+=obc->K[i*n+j]*x[j];ut[i]=-s;}
    for(int i=0;i<m;i++){double s=0;for(int j=0;j<n;j++)s+=obc->K[i*n+j]*x_hat[j];ue[i]=-s;}
    int ok=1; for(int i=0;i<m;i++) if(fabs(ut[i]-ue[i])>tol&&fabs(ut[i])>tol) ok=0;
    free(ut);free(ue); return ok;
}

/* Eigenvalue analysis */
int sp_state_feedback_eigenvalues(const ObserverBasedController *obc,
                                   double *er, double *ei) {
    if(!obc||!er||!ei) return -1;
    int n=obc->n,n2=n*n;
    double *Afb=(double*)malloc((size_t)n2*sizeof(double));
    if(!Afb) return -1;
    sp_copy(obc->A,Afb,n2);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++)
        for(int k=0;k<obc->m;k++) Afb[i*n+j]-=obc->B[i*obc->m+k]*obc->K[k*n+j];
    int ret=obc_eigenvalues(Afb,n,er,ei,200); free(Afb); return ret;
}
int sp_observer_eigenvalues(const ObserverBasedController *obc,
                             double *er, double *ei) {
    return obc_observer_eigenvalues(obc,er,ei);
}
int sp_combined_eigenvalues(const ObserverBasedController *obc,
                             double *er, double *ei) {
    return obc_closed_loop_eigenvalues(obc,er,ei);
}

/* Separation margin */
double sp_separation_margin(const ObserverBasedController *obc) {
    if(!obc) return -1.0;
    int n=obc->n;
    double *fr=(double*)malloc((size_t)n*sizeof(double));
    double *fi=(double*)malloc((size_t)n*sizeof(double));
    double *ore=(double*)malloc((size_t)n*sizeof(double));
    double *oie=(double*)malloc((size_t)n*sizeof(double));
    if(!fr||!fi||!ore||!oie){free(fr);free(fi);free(ore);free(oie);return -1.0;}
    sp_state_feedback_eigenvalues(obc,fr,fi);
    sp_observer_eigenvalues(obc,ore,oie);
    double md=1e100;
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){
        double dr=fr[i]-ore[j],di=fi[i]-oie[j];
        double d=sqrt(dr*dr+di*di); if(d<md) md=d;
    }
    free(fr);free(fi);free(ore);free(oie); return md;
}

/* Stability guarantee */
int sp_stability_guarantee(const ObserverBasedController *obc) {
    if(!obc) return 0;
    int n=obc->n,n2=n*n;
    double *Afb=(double*)malloc((size_t)n2*sizeof(double));
    double *Aob=(double*)malloc((size_t)n2*sizeof(double));
    if(!Afb||!Aob){free(Afb);free(Aob);return 0;}
    sp_copy(obc->A,Afb,n2);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++)
        for(int k=0;k<obc->m;k++) Afb[i*n+j]-=obc->B[i*obc->m+k]*obc->K[k*n+j];
    sp_copy(obc->A,Aob,n2);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++)
        for(int k=0;k<obc->p;k++) Aob[i*n+j]-=obc->L[i*obc->p+k]*obc->C[k*n+j];
    int s1=obc_is_hurwitz(Afb,n,1e-8), s2=obc_is_hurwitz(Aob,n,1e-8);
    free(Afb);free(Aob); return (s1&&s2)?1:0;
}

/* Closed-loop condition number */
double sp_closed_loop_condition(const ObserverBasedController *obc) {
    if(!obc) return -1.0;
    int n=obc->n,N=2*n;
    double *Ac=(double*)calloc((size_t)(N*N),sizeof(double));
    if(!Ac) return -1.0;
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) Ac[i*N+j]=obc->A[i*n+j];
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){
        double s=0;for(int k=0;k<obc->m;k++)s+=obc->B[i*obc->m+k]*obc->K[k*n+j];
        Ac[i*N+(n+j)]=-s;
    }
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){
        double s=0;for(int k=0;k<obc->p;k++)s+=obc->L[i*obc->p+k]*obc->C[k*n+j];
        Ac[(n+i)*N+j]=s;
    }
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){
        double s=obc->A[i*n+j];
        for(int k=0;k<obc->m;k++)s-=obc->B[i*obc->m+k]*obc->K[k*n+j];
        for(int k=0;k<obc->p;k++)s-=obc->L[i*obc->p+k]*obc->C[k*n+j];
        Ac[(n+i)*N+j]=s;
    }
    double fn=0.0; for(int i=0;i<N*N;i++) fn+=Ac[i]*Ac[i];
    free(Ac); return sqrt(fn);
}

/* Print functions */
void sp_print_report(const SeparationResult *r) {
    if(!r){printf("SeparationResult: NULL\n");return;}
    printf("=== Separation Principle Verification ===\n");
    printf("  System order: n=%d\n",r->n);
    printf("  State feedback eigenvalues:\n");
    for(int i=0;i<r->n;i++) printf("    %.4f %+.4fi\n",r->fb_eig_re[i],r->fb_eig_im[i]);
    printf("  Observer eigenvalues:\n");
    for(int i=0;i<r->n;i++) printf("    %.4f %+.4fi\n",r->ob_eig_re[i],r->ob_eig_im[i]);
    printf("  Closed-loop eigenvalues:\n");
    for(int i=0;i<2*r->n;i++) printf("    %.4f %+.4fi\n",r->cl_eig_re[i],r->cl_eig_im[i]);
    printf("  Separation error: %.2e\n",r->separation_error);
    printf("  Separation holds: %s\n",r->separation_holds?"YES":"NO");
}

void sp_print_error_system(const ErrorCoordinateSystem *sys) {
    if(!sys){printf("ErrorCoordinateSystem: NULL\n");return;}
    int n=sys->n;
    printf("=== Error Coordinate System ===\n  A11 = A-BK:\n");
    for(int i=0;i<n;i++){printf("    ");for(int j=0;j<n;j++)printf("%8.4f ",sys->A11[i*n+j]);printf("\n");}
    printf("  A12 = BK:\n");
    for(int i=0;i<n;i++){printf("    ");for(int j=0;j<n;j++)printf("%8.4f ",sys->A12[i*n+j]);printf("\n");}
    printf("  A22 = A-LC:\n");
    for(int i=0;i<n;i++){printf("    ");for(int j=0;j<n;j++)printf("%8.4f ",sys->A22[i*n+j]);printf("\n");}
}
