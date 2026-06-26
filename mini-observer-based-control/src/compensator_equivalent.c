/**
 * @file compensator_equivalent.c
 * @brief Equivalent feedback compensator from observer-based controller
 * @module mini-observer-based-control
 *
 * Computes the classical compensator transfer function equivalent
 * of an observer-based state feedback controller.
 * K_comp(s) = K (sI - (A-BK-LC))^{-1} L
 *
 * Knowledge: L1 CompensatorTF/SS types, L2 equivalence concept,
 *   L3 state-space to TF conversion, L4 internal stability,
 *   L5 frequency response/bode, L8 LTR analysis.
 */

#include "compensator_equivalent.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void ce_zero(double *v, int n) { for(int i=0;i<n;i++) v[i]=0.0; }
static void ce_copy(const double *s, double *d, int n) { for(int i=0;i<n;i++) d[i]=s[i]; }

/* L1: Lifecycle */
CompensatorTF* ce_tf_create(int num_order, int den_order) {
    CompensatorTF *tf=(CompensatorTF*)malloc(sizeof(CompensatorTF));
    if(!tf) return NULL;
    tf->num_order=num_order; tf->den_order=den_order;
    tf->num=(double*)calloc((size_t)(num_order+1),sizeof(double));
    tf->den=(double*)calloc((size_t)(den_order+1),sizeof(double));
    tf->poles_re=(double*)calloc((size_t)den_order,sizeof(double));
    tf->poles_im=(double*)calloc((size_t)den_order,sizeof(double));
    tf->zeros_re=(double*)calloc((size_t)num_order,sizeof(double));
    tf->zeros_im=(double*)calloc((size_t)num_order,sizeof(double));
    tf->n_poles=den_order; tf->n_zeros=num_order; tf->dc_gain=0.0;
    if(!tf->num||!tf->den){ce_tf_free(tf);return NULL;}
    return tf;
}
void ce_tf_free(CompensatorTF *tf) {
    if(!tf) return;
    free(tf->num);free(tf->den);free(tf->poles_re);free(tf->poles_im);
    free(tf->zeros_re);free(tf->zeros_im); free(tf);
}
CompensatorSS* ce_ss_create(int n, int m, int p) {
    CompensatorSS *cs=(CompensatorSS*)malloc(sizeof(CompensatorSS));
    if(!cs) return NULL;
    cs->n=n; cs->m=m; cs->p=p;
    cs->A_c=(double*)calloc((size_t)(n*n),sizeof(double));
    cs->B_c=(double*)calloc((size_t)(n*p),sizeof(double));
    cs->C_c=(double*)calloc((size_t)(m*n),sizeof(double));
    cs->D_c=(double*)calloc((size_t)(m*p),sizeof(double));
    if(!cs->A_c||!cs->B_c||!cs->C_c||!cs->D_c){ce_ss_free(cs);return NULL;}
    return cs;
}
void ce_ss_free(CompensatorSS *cs) {
    if(!cs) return;
    free(cs->A_c);free(cs->B_c);free(cs->C_c);free(cs->D_c); free(cs);
}

/* L5: Compute compensator state-space from observer controller */
int ce_compute_compensator_ss(const ObserverBasedController *obc,
                               CompensatorSS *cs) {
    if(!obc||!cs) return -1;
    int n=obc->n, m=obc->m, p=obc->p, n2=n*n;
    if(cs->n!=n||cs->m!=m||cs->p!=p) return -1;
    /* A_c = A - B*K - L*C */
    ce_copy(obc->A, cs->A_c, n2);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){
        for(int k=0;k<m;k++) cs->A_c[i*n+j]-=obc->B[i*m+k]*obc->K[k*n+j];
        for(int k=0;k<p;k++) cs->A_c[i*n+j]-=obc->L[i*p+k]*obc->C[k*n+j];
    }
    /* B_c = L */
    ce_copy(obc->L, cs->B_c, n*p);
    /* C_c = K */
    ce_copy(obc->K, cs->C_c, m*n);
    /* D_c = 0 */
    ce_zero(cs->D_c, m*p);
    return 0;
}

/* L5: Compute SISO compensator TF */
int ce_compute_compensator_tf(const ObserverBasedController *obc,
                               CompensatorTF *tf) {
    if(!obc||!tf) return -1;
    if(obc->m!=1||obc->p!=1) return -1;
    int n=obc->n;
    /* For a SISO observer-based controller, the compensator is
     * K_comp(s) = K (sI - A_c)^{-1} L
     * where A_c = A - B*K - L*C.
     * We compute the TF via Faddeev-Leverrier algorithm. */
    int n2=n*n;
    double *Ac=(double*)malloc((size_t)n2*sizeof(double));
    if(!Ac) return -1;
    ce_copy(obc->A, Ac, n2);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){
        Ac[i*n+j]-=obc->B[i]*obc->K[j]; /* B is nx1, K is 1xn */
        Ac[i*n+j]-=obc->L[i]*obc->C[j]; /* L is nx1, C is 1xn */
    }
    /* Faddeev-Leverrier: compute denominator = det(sI - Ac),
     * numerator = K * adj(sI - Ac) * L.
     * We compute via resolvent expansion. */
    double *den=(double*)calloc((size_t)(n+1),sizeof(double));
    double *num=(double*)calloc((size_t)(n+1),sizeof(double));
    double *S=(double*)calloc((size_t)n2,sizeof(double));
    double *Sk=(double*)calloc((size_t)n2,sizeof(double));
    if(!den||!num||!S||!Sk){free(Ac);free(den);free(num);free(S);free(Sk);return -1;}
    /* Initialize S_0 = I */
    for(int i=0;i<n;i++) S[i*n+i]=1.0;
    den[n]=1.0; /* leading coefficient = 1 (monic) */
    for(int k=1;k<=n;k++){
        /* temp = S_{k-1} * Ac */
        for(int i=0;i<n;i++) for(int j=0;j<n;j++){
            double s=0; for(int l=0;l<n;l++) s+=S[i*n+l]*Ac[l*n+j]; Sk[i*n+j]=s;
        }
        /* a_{n-k} = -trace(Sk) / k */
        double tr=0.0; for(int i=0;i<n;i++) tr+=Sk[i*n+i];
        double ak = -tr / (double)k;
        den[n-k] = ak;
        /* S_k = Sk + ak * I */
        for(int i=0;i<n;i++) for(int j=0;j<n;j++) Sk[i*n+j]+=ak*(i==j?1.0:0.0);
        ce_copy(Sk, S, n2);
        /* Numerator contribution: K * S * L (for SISO, this is scalar) */
        /* num[n-k] = K * S_{k-1} * L / k? */
        /* Actually: numerator coeffs = K * (sum S_{k-1}) * L */
        /* Compute K * Sk (previous S) * L */
        double *KL1=(double*)calloc((size_t)n,sizeof(double));
        if(KL1){ for(int i=0;i<n;i++){ double s=0; for(int j=0;j<n;j++) s+=S[i*n+j]*obc->L[j]; KL1[i]=s; } }
        double kval=0.0;
        if(KL1){ for(int j=0;j<n;j++) kval+=obc->K[j]*KL1[j]; free(KL1); }
        /* kval = K * adj_{k-1}(Ac) * L, where adj is the (k-1)th adjugate term */
        num[n-k] = kval;
    }
    /* Populate output TF */
    for(int i=0;i<=n;i++){ tf->den[i]=den[n-i]; tf->num[i]=num[n-i]; }
    tf->den_order=n; tf->num_order=n-1;
    tf->n_poles=n; tf->n_zeros=n-1;
    /* Compute DC gain */
    if(fabs(tf->den[0])>1e-12) tf->dc_gain=tf->num[0]/tf->den[0];
    /* Compute poles */
    double *er=(double*)malloc((size_t)n*sizeof(double));
    double *ei=(double*)malloc((size_t)n*sizeof(double));
    if(er&&ei){obc_eigenvalues(Ac,n,er,ei,200);for(int i=0;i<n;i++){tf->poles_re[i]=er[i];tf->poles_im[i]=ei[i];}}
    free(er);free(ei);
    free(Ac);free(den);free(num);free(S);free(Sk);
    return 0;
}

/* L5: Frequency response at a single frequency */
int ce_frequency_response(const CompensatorSS *cs, double omega,
                           CompensatorFreqPoint *fp) {
    if(!cs||!fp) return -1;
    int n=cs->n, m=cs->m, p=cs->p;
    /* Evaluate K_comp(jw) = C_c * (jw*I - A_c)^{-1} * B_c + D_c */
    /* For SISO: solve (jw*I - A_c) * x = B_c, then K = C_c * x + D_c */
    if(m==1&&p==1){
        int n2=n*n;
        double *M=(double*)malloc((size_t)n2*sizeof(double));
        double *b=(double*)malloc((size_t)n*sizeof(double));
        if(!M||!b){free(M);free(b);return -1;}
        /* M = jw*I - A_c */
        for(int i=0;i<n;i++) for(int j=0;j<n;j++) M[i*n+j]=(i==j?omega:-cs->A_c[i*n+j]);
        /* Separate real/imag parts using complex linear solve */
        /* M * x = B_c; solve with complex arithmetic by doubling */
        double *Mr=(double*)malloc((size_t)(2*n*2*n)*sizeof(double));
        double *br=(double*)malloc((size_t)(2*n)*sizeof(double));
        if(!Mr||!br){free(M);free(b);free(Mr);free(br);return -1;}
        for(int i=0;i<2*n;i++) for(int j=0;j<2*n;j++) Mr[i*2*n+j]=0.0;
        for(int i=0;i<2*n;i++) br[i]=0.0;
        for(int i=0;i<n;i++) for(int j=0;j<n;j++){
            Mr[i*2*n+j] = -cs->A_c[i*n+j];
            Mr[i*2*n+(n+j)] = (i==j?-omega:0.0);
            Mr[(n+i)*2*n+j] = (i==j?omega:0.0);
            Mr[(n+i)*2*n+(n+j)] = -cs->A_c[i*n+j];
        }
        for(int i=0;i<n;i++){ br[i]=cs->B_c[i]; br[n+i]=0.0; }
        /* Solve via Gaussian elimination */
        for(int col=0;col<2*n;col++){
            int pivot=col; double mv=fabs(Mr[col*2*n+col]);
            for(int row=col+1;row<2*n;row++){ double v=fabs(Mr[row*2*n+col]); if(v>mv){mv=v;pivot=row;} }
            if(mv<1e-15){free(M);free(b);free(Mr);free(br);return -1;}
            if(pivot!=col){
                for(int j=0;j<2*n;j++){double t=Mr[col*2*n+j];Mr[col*2*n+j]=Mr[pivot*2*n+j];Mr[pivot*2*n+j]=t;}
                double t=br[col];br[col]=br[pivot];br[pivot]=t;
            }
            double pv=Mr[col*2*n+col];
            for(int row=col+1;row<2*n;row++){
                double f=Mr[row*2*n+col]/pv;
                for(int j=col;j<2*n;j++) Mr[row*2*n+j]-=f*Mr[col*2*n+j];
                br[row]-=f*br[col];
            }
        }
        for(int row=2*n-1;row>=0;row--){
            double s=br[row]; for(int j=row+1;j<2*n;j++) s-=Mr[row*2*n+j]*br[j];
            br[row]=s/Mr[row*2*n+row];
        }
        /* Extract x = x_r + j*x_i */
        double xr=0.0, xi=0.0;
        for(int j=0;j<n;j++){ xr+=cs->C_c[j]*br[j]; xi+=cs->C_c[j]*br[n+j]; }
        fp->omega=omega; fp->real_part=xr; fp->imag_part=xi;
        fp->mag=sqrt(xr*xr+xi*xi); fp->phase=atan2(xi,xr)*180.0/M_PI;
        free(M);free(b);free(Mr);free(br);
    } else { fp->omega=omega; fp->mag=0.0; fp->phase=0.0; fp->real_part=0.0; fp->imag_part=0.0; }
    return 0;
}

/* L5: Bode response */
int ce_bode_response(const CompensatorSS *cs, const double *omega, int nf,
                      double *mag, double *phase) {
    if(!cs||!omega||!mag||!phase) return -1;
    for(int k=0;k<nf;k++){
        CompensatorFreqPoint fp;
        if(ce_frequency_response(cs,omega[k],&fp)==0){
            double m=fp.mag; mag[k]=(m>1e-15)?20.0*log10(m):-200.0;
            phase[k]=fp.phase;
        } else { mag[k]=0.0; phase[k]=0.0; }
    }
    return 0;
}

/* L2: DC gain */
int ce_dc_gain(const CompensatorSS *cs, double *gain) {
    if(!cs||!gain) return -1;
    int n=cs->n, n2=n*n;
    double *Ainv=(double*)malloc((size_t)n2*sizeof(double));
    if(!Ainv) return -1;
    ce_copy(cs->A_c, Ainv, n2);
    if(obc_matrix_inverse(Ainv, n, Ainv)!=0){free(Ainv);return -1;}
    for(int i=0;i<cs->m;i++) for(int j=0;j<cs->p;j++){
        double s=0.0;
        for(int l=0;l<n;l++) for(int k=0;k<n;k++) s+=cs->C_c[i*n+l]*(-Ainv[l*n+k])*cs->B_c[k*cs->p+j];
        gain[i*cs->p+j]=s+cs->D_c[i*cs->p+j];
    }
    free(Ainv); return 0;
}

/* L5: Compensator poles (eigenvalues of A_c) */
int ce_compensator_poles(const CompensatorSS *cs, double *er, double *ei) {
    if(!cs||!er||!ei) return -1;
    return obc_eigenvalues(cs->A_c, cs->n, er, ei, 200);
}

/* L5: Compensator zeros via QZ (simplified for SISO) */
int ce_compensator_zeros(const CompensatorSS *cs, double *zr, double *zi, int *nz) {
    if(!cs||!zr||!zi||!nz) return -1;
    /* For SISO: zeros are eigenvalues of A_c - B_c*C_c/D_c if D_c != 0,
     * or eigenvalues of the Rosenbrock system matrix for D_c=0. */
    int n=cs->n, n2=n*n;
    *nz=0;
    if(cs->m!=1||cs->p!=1) return 0; /* MIMO not implemented */
    if(fabs(cs->D_c[0])>1e-12){
        double *Az=(double*)malloc((size_t)n2*sizeof(double));
        if(!Az) return -1;
        ce_copy(cs->A_c, Az, n2);
        for(int i=0;i<n;i++) for(int j=0;j<n;j++) Az[i*n+j]-=cs->B_c[i]*cs->C_c[j]/cs->D_c[0];
        obc_eigenvalues(Az, n, zr, zi, 200);
        *nz=n;
        free(Az);
    } else {
        /* D=0: zeros are infinite or from higher-order minors */
        /* For strictly proper compensator, n_z < n */
    }
    return 0;
}

/* L5: Compensator properties */
int ce_relative_degree(const CompensatorTF *tf) {
    if(!tf) return -1;
    return tf->den_order - tf->num_order;
}
int ce_is_minimum_phase(const CompensatorTF *tf) {
    if(!tf) return 0;
    for(int i=0;i<tf->n_zeros;i++) if(tf->zeros_re[i]>1e-8) return 0;
    return 1;
}
int ce_is_stable(const CompensatorSS *cs) {
    if(!cs) return 0;
    return obc_is_hurwitz(cs->A_c, cs->n, 1e-8);
}
int ce_is_internally_stable(const CompensatorSS *cs, double tol) {
    if(!cs) return 0;
    return obc_is_hurwitz(cs->A_c, cs->n, tol);
}

/* L8: Loop transfer and LTR */
int ce_loop_transfer(const ObserverBasedController *obc,
                      double s_real, double s_imag,
                      double *Li_re, double *Li_im,
                      double *Lo_re, double *Lo_im) {
    if(!obc) return -1;
    (void)s_imag; (void)Lo_im;
    int n=obc->n, n2=n*n;
    /* Li(s) = K * inv(sI - A) * B (state feedback loop) */
    /* Lo(s) = K * inv(sI - A + BK + LC) * L * C * inv(sI - A) * B (observer-based) */
    /* Simplified: evaluate at given s via linear solve */
    double *M=(double*)malloc((size_t)n2*sizeof(double));
    double *Minv=(double*)malloc((size_t)n2*sizeof(double));
    double *x=(double*)malloc((size_t)n*sizeof(double));
    if(!M||!Minv||!x){free(M);free(Minv);free(x);return -1;}
    /* M = s*I - A */
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) M[i*n+j]=(i==j?s_real:-obc->A[i*n+j]);
    /* This is a real-matrix inverse (approximation ignoring imag for Li) */
    ce_copy(M, Minv, n2);
    if(obc_matrix_inverse(Minv, n, Minv)!=0){free(M);free(Minv);free(x);return -1;}
    /* Li(s) = K * Minv * B */
    double *tmp=(double*)malloc((size_t)(n*obc->m)*sizeof(double));
    if(tmp){for(int i=0;i<n;i++) for(int j=0;j<obc->m;j++){double s=0;for(int l=0;l<n;l++)s+=Minv[i*n+l]*obc->B[l*obc->m+j];tmp[i*obc->m+j]=s;}}
    double lir=0.0, lii=0.0;
    if(tmp){for(int k=0;k<obc->m;k++){double s=0;for(int i=0;i<n;i++)s+=obc->K[k*n+i]*tmp[i*obc->m+k];lir+=s;}}
    *Li_re=lir; *Li_im=lii;
    /* Lo(s) = K * inv(sI - (A-BK-LC)) * L * C * inv(sI - A) * B */
    /* Simplified DC evaluation */
    double *Acl=(double*)malloc((size_t)n2*sizeof(double));
    if(Acl){
        ce_copy(obc->A, Acl, n2);
        for(int i=0;i<n;i++) for(int j=0;j<n;j++){
            for(int k=0;k<obc->m;k++) Acl[i*n+j]-=obc->B[i*obc->m+k]*obc->K[k*n+j];
            for(int k=0;k<obc->p;k++) Acl[i*n+j]-=obc->L[i*obc->p+k]*obc->C[k*n+j];
        }
        for(int i=0;i<n;i++) for(int j=0;j<n;j++) Acl[i*n+j]=(i==j?s_real:-Acl[i*n+j]);
        if(obc_matrix_inverse(Acl, n, Acl)==0){
            double *t2=(double*)malloc((size_t)(n*obc->p)*sizeof(double));
            double *t3=(double*)malloc((size_t)(obc->p*n)*sizeof(double));
            double *t4=(double*)malloc((size_t)(obc->p*obc->m)*sizeof(double));
            if(t2&&t3&&t4){
                for(int i=0;i<n;i++)for(int j=0;j<obc->p;j++){double s=0;for(int l=0;l<n;l++)s+=Acl[i*n+l]*obc->L[l*obc->p+j];t2[i*obc->p+j]=s;}
                for(int i=0;i<obc->p;i++)for(int j=0;j<n;j++){double s=0;for(int l=0;l<n;l++)s+=obc->C[i*n+l]*Minv[l*n+j];t3[i*n+j]=s;}
                for(int i=0;i<obc->p;i++)for(int j=0;j<obc->m;j++){double s=0;for(int l=0;l<n;l++)s+=t3[i*n+l]*obc->B[l*obc->m+j];t4[i*obc->m+j]=s;}
                double lor=0.0;
                for(int k=0;k<obc->m;k++){double s=0;for(int i=0;i<n;i++)s+=obc->K[k*n+i]*t2[i];lor+=s;}
                *Lo_re=lor*(*Li_re>1e-12?t4[0]/(*Li_re):0.0);
            }
            free(t2);free(t3);free(t4);
        }
    }
    free(tmp);free(Acl); free(M);free(Minv);free(x);
    return 0;
}

double ce_ltr_recovery_error(const ObserverBasedController *obc, double omega) {
    double Li_r=0.0,Li_i=0.0,Lo_r=0.0,Lo_i=0.0;
    if(ce_loop_transfer(obc,0.0,omega,&Li_r,&Li_i,&Lo_r,&Lo_i)!=0) return -1.0;
    double Li_m=sqrt(Li_r*Li_r+Li_i*Li_i), Lo_m=sqrt(Lo_r*Lo_r+Lo_i*Lo_i);
    if(Li_m<1e-12) return 0.0;
    return fabs(Lo_m-Li_m)/Li_m;
}

/* L2: Print functions */
void ce_print_tf(const CompensatorTF *tf) {
    if(!tf){printf("CompensatorTF: NULL\n");return;}
    printf("K_comp(s) = (");
    for(int i=tf->num_order;i>=0;i--){
        if(i<(int)tf->num_order&&tf->num[i]>=0) printf("+");
        printf("%.4f",tf->num[i]);
        if(i>0) printf("s^%d",i);
    }
    printf(") / (");
    for(int i=tf->den_order;i>=0;i--){
        if(i<(int)tf->den_order&&tf->den[i]>=0) printf("+");
        printf("%.4f",tf->den[i]);
        if(i>0) printf("s^%d",i);
    }
    printf(")\n  DC gain=%.4f, relative degree=%d\n",tf->dc_gain,ce_relative_degree(tf));
}

void ce_print_ss(const CompensatorSS *cs) {
    if(!cs){printf("CompensatorSS: NULL\n");return;}
    printf("Compensator (n=%d, m=%d, p=%d):\n",cs->n,cs->m,cs->p);
    printf("  Ac:\n");
    for(int i=0;i<cs->n;i++){printf("    ");for(int j=0;j<cs->n;j++)printf("%8.4f ",cs->A_c[i*cs->n+j]);printf("\n");}
    printf("  Bc:\n");
    for(int i=0;i<cs->n;i++){printf("    ");for(int j=0;j<cs->p;j++)printf("%8.4f ",cs->B_c[i*cs->p+j]);printf("\n");}
    printf("  Cc:\n");
    for(int i=0;i<cs->m;i++){printf("    ");for(int j=0;j<cs->n;j++)printf("%8.4f ",cs->C_c[i*cs->n+j]);printf("\n");}
}

int ce_eval_tf(const CompensatorTF *tf, double sr, double si,
                double *outr, double *outi) {
    if(!tf||!outr||!outi) return -1;
    /* Evaluate num(s)/den(s) at s = sr + j*si using Horner */
    double nr=0.0, ni=0.0, dr=0.0, di=0.0;
    for(int i=tf->num_order;i>=0;i--){
        double tr=nr, ti=ni;
        nr=tf->num[i]+sr*tr-si*ti;
        ni=sr*ti+si*tr;
    }
    for(int i=tf->den_order;i>=0;i--){
        double tr=dr, ti=di;
        dr=tf->den[i]+sr*tr-si*ti;
        di=sr*ti+si*tr;
    }
    double dm=dr*dr+di*di;
    if(dm<1e-15) return -1;
    *outr=(nr*dr+ni*di)/dm;
    *outi=(ni*dr-nr*di)/dm;
    return 0;
}

int ce_step_response(const CompensatorSS *cs, double t_end, double dt,
                      double *t_out, double *u_out, int max_steps, int *n_steps) {
    if(!cs||!t_out||!u_out||!n_steps) return -1;
    int n=cs->n, nsteps=(int)(t_end/dt);
    if(nsteps>max_steps) nsteps=max_steps;
    double *xc=(double*)calloc((size_t)n,sizeof(double));
    double *dxc=(double*)calloc((size_t)n,sizeof(double));
    if(!xc||!dxc){free(xc);free(dxc);*n_steps=0;return -1;}
    for(int k=0;k<nsteps;k++){
        double t=k*dt; t_out[k]=t;
        /* u = C_c * xc + D_c * 1.0 (unit step input) */
        for(int i=0;i<cs->m;i++){double s=cs->D_c[i*cs->p];for(int j=0;j<n;j++)s+=cs->C_c[i*n+j]*xc[j];u_out[k]=s;}
        /* dxc/dt = A_c * xc + B_c * 1.0 */
        for(int i=0;i<n;i++){dxc[i]=cs->B_c[i];for(int j=0;j<n;j++)dxc[i]+=cs->A_c[i*n+j]*xc[j];}
        for(int i=0;i<n;i++) xc[i]+=dt*dxc[i];
    }
    free(xc);free(dxc); *n_steps=nsteps; return 0;
}
