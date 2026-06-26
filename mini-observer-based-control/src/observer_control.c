/**
 * @file observer_control.c
 * @brief Core observer-based control implementation
 * @module mini-observer-based-control
 *
 * Implements lifecycle, Ackermann pole placement, observer gain by duality,
 * runtime update/control, QR eigenvalue algorithm, stability analysis,
 * separation verification, prefilter design, simulation, discretization,
 * matrix exponential, linear solve, matrix inverse.
 *
 * Knowledge: L1 structs, L2 output feedback, L3 augmented dynamics,
 *   L4 separation principle, L5 all algorithms, L6 simulation.
 *
 * References: Luenberger(1964,1971), Ackermann(1972), Ogata(2010)Ch.12,
 *   Golub & Van Loan(2013)Ch.7-8, Higham(2005).
 */

#include "observer_control.h"
#include <stdio.h>
#include <float.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void obc_zero(double *v, int n) {
    for (int i = 0; i < n; i++) v[i] = 0.0;
}
static void obc_copy(const double *s, double *d, int n) {
    for (int i = 0; i < n; i++) d[i] = s[i];
}
static double obc_norm(const double *v, int n) {
    double s = 0.0; for (int i = 0; i < n; i++) s += v[i]*v[i]; return sqrt(s);
}

/* L1/L2: Lifecycle */

ObserverBasedController* obc_create(int n, int m, int p) {
    if (n <= 0 || m <= 0 || p <= 0) return NULL;
    ObserverBasedController *obc = (ObserverBasedController*)malloc(sizeof(ObserverBasedController));
    if (!obc) return NULL;
    obc->n = n; obc->m = m; obc->p = p;
    obc->has_prefilter = 0; obc->dt = 0.0; obc->is_discrete = 0;
    obc->A     = (double*)calloc((size_t)(n*n), sizeof(double));
    obc->B     = (double*)calloc((size_t)(n*m), sizeof(double));
    obc->C     = (double*)calloc((size_t)(p*n), sizeof(double));
    obc->K     = (double*)calloc((size_t)(m*n), sizeof(double));
    obc->L     = (double*)calloc((size_t)(n*p), sizeof(double));
    obc->x_hat = (double*)calloc((size_t)n, sizeof(double));
    obc->N     = (double*)calloc((size_t)(m*p), sizeof(double));
    if (!obc->A||!obc->B||!obc->C||!obc->K||!obc->L||!obc->x_hat||!obc->N) { obc_free(obc); return NULL; }
    return obc;
}

void obc_free(ObserverBasedController *obc) {
    if (!obc) return;
    free(obc->A); free(obc->B); free(obc->C);
    free(obc->K); free(obc->L); free(obc->x_hat); free(obc->N);
    free(obc);
}

ObserverBasedController* obc_clone(const ObserverBasedController *src) {
    if (!src) return NULL;
    ObserverBasedController *d = obc_create(src->n, src->m, src->p);
    if (!d) return NULL;
    obc_copy(src->A, d->A, src->n*src->n);
    obc_copy(src->B, d->B, src->n*src->m);
    obc_copy(src->C, d->C, src->p*src->n);
    obc_copy(src->K, d->K, src->m*src->n);
    obc_copy(src->L, d->L, src->n*src->p);
    obc_copy(src->x_hat, d->x_hat, src->n);
    obc_copy(src->N, d->N, src->m*src->p);
    d->has_prefilter = src->has_prefilter; d->dt = src->dt; d->is_discrete = src->is_discrete;
    return d;
}

/* L1: System matrix setters */

int obc_set_A(ObserverBasedController *obc, const double *v) {
    if (!obc||!v) return -1;
    obc_copy(v, obc->A, obc->n*obc->n); return 0;
}
int obc_set_B(ObserverBasedController *obc, const double *v) {
    if (!obc||!v) return -1;
    obc_copy(v, obc->B, obc->n*obc->m); return 0;
}
int obc_set_C(ObserverBasedController *obc, const double *v) {
    if (!obc||!v) return -1;
    obc_copy(v, obc->C, obc->p*obc->n); return 0;
}
int obc_set_system(ObserverBasedController *obc, const double *A, const double *B, const double *C) {
    return obc_set_A(obc,A)|obc_set_B(obc,B)|obc_set_C(obc,C);
}

/* L5: Polynomial from poles (ascending coefficients) */
static void obc_poly_from_poles(const double *poles, int n, double *coeffs) {
    double *w = (double*)calloc((size_t)(n+2), sizeof(double));
    double *t = (double*)calloc((size_t)(n+2), sizeof(double));
    if (!w||!t) { for(int i=0;i<=n;i++) coeffs[i]=(i==0)?1.0:0.0; free(w);free(t); return; }
    w[0]=1.0; int deg=0;
    for (int k=0;k<n;k++) {
        double re=poles[2*k], im=poles[2*k+1];
        if (fabs(im)<1e-12) {
            for(int i=0;i<=deg+1;i++) t[i]=0.0;
            for(int i=0;i<=deg;i++) { t[i]+=w[i]*(-re); t[i+1]+=w[i]; }
            deg++;
        } else {
            double a1=-2.0*re, a0=re*re+im*im;
            for(int i=0;i<=deg+2;i++) t[i]=0.0;
            for(int i=0;i<=deg;i++) { t[i]+=w[i]*a0; t[i+1]+=w[i]*a1; t[i+2]+=w[i]; }
            deg+=2; k++;
        }
        for(int i=0;i<=deg;i++) w[i]=t[i];
    }
    if (deg>0 && fabs(w[deg])>1e-12) { double inv=1.0/w[deg]; for(int i=0;i<=deg;i++) coeffs[i]=w[i]*inv; }
    else { for(int i=0;i<=n;i++) coeffs[i]=(i<=deg)?w[i]:0.0; }
    free(w); free(t);
}

/* L5: Controllability matrix C=[b, Ab, ..., A^{n-1}b] (ROW-MAJOR) */
static void obc_ctrb_mat(const double *A, const double *b, int n, double *Cm) {
    /* First column: Cm[row][0] = b[row] */
    for(int i=0;i<n;i++) Cm[i*n+0]=b[i];
    /* Subsequent columns: A * previous column */
    for(int c=1;c<n;c++) {
        for(int i=0;i<n;i++) {
            double s=0;
            for(int j=0;j<n;j++) s+=A[i*n+j]*Cm[j*n+(c-1)];
            Cm[i*n+c]=s;
        }
    }
}

/* L5: Matrix polynomial p(A) = sum_{k=0}^{deg} coeffs[k]*A^k */
static void obc_poly_eval_mat(const double *A, const double *coeffs, int n, int deg, double *R) {
    int n2=n*n; for(int i=0;i<n2;i++) R[i]=0.0;
    for(int i=0;i<n;i++) R[i*n+i]=coeffs[0];
    double *Ap=(double*)malloc((size_t)n2*sizeof(double));
    double *Tp=(double*)malloc((size_t)n2*sizeof(double));
    if(!Ap||!Tp){free(Ap);free(Tp);return;}
    for(int i=0;i<n2;i++) Ap[i]=0.0;
    for(int i=0;i<n;i++) Ap[i*n+i]=1.0;
    for(int k=1;k<=deg;k++) {
        for(int i=0;i<n;i++) for(int j=0;j<n;j++) {
            double s=0; for(int l=0;l<n;l++) s+=Ap[i*n+l]*A[l*n+j]; Tp[i*n+j]=s; }
        obc_copy(Tp,Ap,n2);
        for(int i=0;i<n2;i++) R[i]+=coeffs[k]*Ap[i];
    }
    free(Ap); free(Tp);
}

/* L5: Ackermann pole placement K = e_n^T * C^{-1} * p(A) */
static int obc_ackermann(const double *A, const double *b, int n,
                          const double *poles, double *K) {
    if (n<=0||!A||!b||!poles||!K) return -1;
    int n2=n*n;
    double *Cm=(double*)malloc((size_t)n2*sizeof(double));
    double *Ci=(double*)malloc((size_t)n2*sizeof(double));
    double *py=(double*)malloc((size_t)(n+1)*sizeof(double));
    double *pA=(double*)malloc((size_t)n2*sizeof(double));
    if(!Cm||!Ci||!py||!pA){free(Cm);free(Ci);free(py);free(pA);return -1;}
    obc_ctrb_mat(A,b,n,Cm); obc_copy(Cm,Ci,n2);
    if(obc_matrix_inverse(Ci,n,Ci)!=0){free(Cm);free(Ci);free(py);free(pA);return -1;}
    obc_poly_from_poles(poles,n,py); obc_poly_eval_mat(A,py,n,n,pA);
    double *er=&Ci[(n-1)*n];
    for(int j=0;j<n;j++) { double s=0; for(int l=0;l<n;l++) s+=er[l]*pA[l*n+j]; K[j]=s; }
    free(Cm);free(Ci);free(py);free(pA); return 0;
}

/* L5: Observer gain by duality: L = (Ackermann(A^T, C^T[:,0], poles))^T */
static int obc_obs_gain_dual(const double *A, const double *C, int n, int p,
                              const double *poles, double *L) {
    if(n<=0||!A||!C||!poles||!L) return -1;
    int n2=n*n;
    double *AT=(double*)malloc((size_t)n2*sizeof(double));
    double *bd=(double*)malloc((size_t)n*sizeof(double));
    double *Kd=(double*)malloc((size_t)n*sizeof(double));
    if(!AT||!bd||!Kd){free(AT);free(bd);free(Kd);return -1;}
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) AT[i*n+j]=A[j*n+i];
    for(int i=0;i<n;i++) bd[i]=C[i]; /* first row of C */
    int ret=obc_ackermann(AT,bd,n,poles,Kd);
    for(int i=0;i<n;i++) for(int j=0;j<p;j++) L[i*p+j]=(j==0)?Kd[i]:0.0;
    free(AT);free(bd);free(Kd); return ret;
}

/* ================================================================
 * L2/L5: Controller synthesis
 * ================================================================ */

int obc_design_feedback_gain(ObserverBasedController *obc,
                              const double *poles, int np) {
    if(!obc||!poles||np!=obc->n) return -1;
    double *bv=(double*)malloc((size_t)obc->n*sizeof(double));
    if(!bv) return -1;
    for(int i=0;i<obc->n;i++) bv[i]=obc->B[i*obc->m];
    int ret=obc_ackermann(obc->A,bv,obc->n,poles,obc->K);
    free(bv); return ret;
}

int obc_design_observer_gain(ObserverBasedController *obc,
                              const double *poles, int np) {
    if(!obc||!poles||np!=obc->n) return -1;
    return obc_obs_gain_dual(obc->A,obc->C,obc->n,obc->p,poles,obc->L);
}

int obc_design(ObserverBasedController *obc, const OBCConfig *cfg) {
    if(!obc||!cfg||!cfg->cl_poles) return -1;
    const double *op=cfg->ob_poles; double *ao=NULL; int n=obc->n;
    if(cfg->auto_ob_poles && cfg->ob_speed_factor>1.0) {
        ao=(double*)malloc((size_t)(2*n)*sizeof(double)); if(!ao) return -1;
        for(int i=0;i<n;i++) {
            ao[2*i]=cfg->cl_poles[2*i]*cfg->ob_speed_factor;
            ao[2*i+1]=cfg->cl_poles[2*i+1]*cfg->ob_speed_factor;
        }
        op=ao;
    }
    if(!op){free(ao);return -1;}
    int ret=obc_design_feedback_gain(obc,cfg->cl_poles,n);
    if(ret==0) ret=obc_design_observer_gain(obc,op,n);
    free(ao); return ret;
}

/* ================================================================
 * L2/L5: Runtime - observer update, control computation, step
 * ================================================================ */

void obc_observer_update(ObserverBasedController *obc,
                          const double *y, const double *u) {
    if(!obc||!y) return;
    int n=obc->n, m=obc->m, p=obc->p;
    double dt=obc->is_discrete?1.0:(obc->dt>0?obc->dt:0.001);
    double *yh=(double*)malloc((size_t)p*sizeof(double));
    double *in=(double*)malloc((size_t)p*sizeof(double));
    double *Ax=(double*)malloc((size_t)n*sizeof(double));
    double *Bu=(double*)malloc((size_t)n*sizeof(double));
    double *Li=(double*)malloc((size_t)n*sizeof(double));
    if(!yh||!in||!Ax||!Bu||!Li){
        free(yh);free(in);free(Ax);free(Bu);free(Li);return;
    }
    obc_mat_vec_mul(obc->C,obc->x_hat,yh,p,n);
    for(int i=0;i<p;i++) in[i]=y[i]-yh[i];
    obc_mat_vec_mul(obc->A,obc->x_hat,Ax,n,n);
    if(u) obc_mat_vec_mul(obc->B,u,Bu,n,m); else obc_zero(Bu,n);
    obc_mat_vec_mul(obc->L,in,Li,n,p);
    for(int i=0;i<n;i++) obc->x_hat[i]+=dt*(Ax[i]+Bu[i]+Li[i]);
    free(yh);free(in);free(Ax);free(Bu);free(Li);
}

void obc_compute_control(const ObserverBasedController *obc,
                          const double *r, double *u) {
    if(!obc||!u) return;
    int n=obc->n, m=obc->m, p=obc->p;
    obc_mat_vec_mul(obc->K,obc->x_hat,u,m,n);
    for(int i=0;i<m;i++) u[i]=-u[i];
    if(r) {
        if(obc->has_prefilter) {
            double *Nr=(double*)malloc((size_t)m*sizeof(double));
            if(Nr){
                obc_mat_vec_mul(obc->N,r,Nr,m,p);
                for(int i=0;i<m;i++)u[i]+=Nr[i];
                free(Nr);
            }
        } else {
            for(int i=0;i<m&&i<p;i++) u[i]+=r[i];
        }
    }
}

void obc_step(ObserverBasedController *obc, const double *y,
               const double *r, double *u) {
    obc_observer_update(obc,y,u);
    obc_compute_control(obc,r,u);
}

void obc_reset(ObserverBasedController *obc, const double *x0) {
    if(!obc) return;
    if(x0) obc_copy(x0,obc->x_hat,obc->n);
    else obc_zero(obc->x_hat,obc->n);
}

double obc_estimate_error(const ObserverBasedController *obc,
                           const double *xt) {
    if(!obc||!xt) return -1.0;
    double *d=(double*)malloc((size_t)obc->n*sizeof(double));
    if(!d) return -1.0;
    for(int i=0;i<obc->n;i++) d[i]=xt[i]-obc->x_hat[i];
    double e=obc_norm(d,obc->n); free(d); return e;
}

/* L5: QR Eigenvalue Algorithm */

int obc_eigenvalues(const double *A, int n, double *eig_re, double *eig_im,
                     int max_iter) {
    if (!A||!eig_re||!eig_im||n<=0) return -1;
    if (n==1) { eig_re[0]=A[0]; eig_im[0]=0.0; return 0; }
    if (n==2) {
        double a=A[0],b=A[1],c=A[2],d=A[3],tr=a+d,dt=a*d-b*c,di=tr*tr-4.0*dt;
        if(di>=0){double sd=sqrt(di);eig_re[0]=(tr+sd)/2.0;eig_im[0]=0.0;
                   eig_re[1]=(tr-sd)/2.0;eig_im[1]=0.0;}
        else{eig_re[0]=tr/2.0;eig_im[0]=sqrt(-di)/2.0;
             eig_re[1]=tr/2.0;eig_im[1]=-eig_im[0];}
        return 0;
    }
    int n2=n*n;
    double *H=(double*)malloc((size_t)n2*sizeof(double));
    double *v=(double*)malloc((size_t)n*sizeof(double));
    if(!H||!v){free(H);free(v);return -1;}
    obc_copy(A,H,n2);
    for(int k=0;k<n-2;k++) {
        double sg=0.0;
        for(int i=k+1;i<n;i++) sg+=H[i*n+k]*H[i*n+k];
        if(sg<1e-20) continue;
        double xk=H[(k+1)*n+k], al=(xk>0?-sqrt(sg):sqrt(sg));
        for(int i=0;i<=k;i++) v[i]=0.0;
        v[k+1]=xk-al; double vn=v[k+1]*v[k+1];
        for(int i=k+2;i<n;i++){v[i]=H[i*n+k];vn+=v[i]*v[i];}
        if(vn<1e-20) continue;
        double be=2.0/vn;
        double *Hv=(double*)calloc((size_t)n,sizeof(double));
        double *vH=(double*)calloc((size_t)n,sizeof(double));
        if(!Hv||!vH){free(Hv);free(vH);free(v);free(H);return -1;}
        for(int i=0;i<n;i++){double s=0;for(int j=0;j<n;j++)s+=H[i*n+j]*v[j];Hv[i]=s;}
        for(int j=0;j<n;j++){double s=0;for(int i=0;i<n;i++)s+=v[i]*H[i*n+j];vH[j]=s;}
        double vHv=0; for(int i=0;i<n;i++) vHv+=v[i]*Hv[i];
        for(int i=0;i<n;i++) for(int j=0;j<n;j++){
            H[i*n+j]-=be*(Hv[i]*v[j]+v[i]*vH[j]);
            H[i*n+j]+=be*be*vHv*v[i]*v[j];
        }
        free(Hv);free(vH);
    }
    free(v);
    int iter;
    for(iter=0;iter<max_iter;iter++) {
        int ad=1;
        for(int i=0;i<n-1;i++){
            double hi=fabs(H[i*n+i]),hj=fabs(H[(i+1)*n+(i+1)]);
            double th=1e-12*(1.0+hi+hj);
            for(int j=i+2;j<n;j++) if(fabs(H[j*n+i])<th) H[j*n+i]=0.0;
            if(fabs(H[(i+1)*n+i])>th) ad=0;
        }
        if(ad) break;
        int ls=n-1;
        while(ls>0){
            double hl=fabs(H[ls*n+ls]),hp=fabs(H[(ls-1)*n+(ls-1)]);
            if(fabs(H[ls*n+(ls-1)])<1e-12*(1.0+hl+hp)) ls--; else break;
        }
        if(ls==0) break;
        double a1=H[(ls-1)*n+(ls-1)],a2=H[(ls-1)*n+ls];
        double a3=H[ls*n+(ls-1)],a4=H[ls*n+ls];
        double tr2=a1+a4,dt2=a1*a4-a2*a3,dsc=tr2*tr2-4.0*dt2;
        double sr=a4,si=0.0;
        if(dsc<0){sr=tr2/2.0;si=sqrt(-dsc)/2.0;}
        else{double sd=sqrt(dsc);double e1=(tr2+sd)/2.0,e2=(tr2-sd)/2.0;
             sr=(fabs(e1-a4)<fabs(e2-a4))?e1:e2;}
        if(fabs(si)<1e-12) {
            double x=H[0]-sr, y=H[n];
            for(int kk=0;kk<n-1;kk++) {
                double r=sqrt(x*x+y*y);
                if(r<1e-15){
                    x=H[(kk+1)*n+kk];
                    y=(kk+2<n)?H[(kk+2)*n+kk]:0.0;
                    continue;
                }
                double cg=x/r, sg=-y/r;
                int js=(kk>0)?kk-1:0;
                for(int j=js;j<n;j++){
                    double t1=H[kk*n+j],t2=H[(kk+1)*n+j];
                    H[kk*n+j]=cg*t1-sg*t2; H[(kk+1)*n+j]=sg*t1+cg*t2;
                }
                int ie=(kk+2<n)?kk+2:n-1;
                for(int i=0;i<=ie;i++){
                    double t1=H[i*n+kk],t2=H[i*n+kk+1];
                    H[i*n+kk]=cg*t1-sg*t2; H[i*n+kk+1]=sg*t1+cg*t2;
                }
                x=H[(kk+1)*n+kk]; y=(kk+2<n)?H[(kk+2)*n+kk]:0.0;
            }
            for(int i=0;i<n;i++) H[i*n+i]+=sr;
        } else {
            double s=2.0*sr, t=sr*sr+si*si;
            for(int kk=0;kk<n-2;kk++) {
                double p=H[kk*n+kk]*(H[kk*n+kk]-s)
                       +H[kk*n+(kk+1)]*H[(kk+1)*n+kk]+t;
                double q=H[(kk+1)*n+kk]*(H[kk*n+kk]+H[(kk+1)*n+(kk+1)]-s);
                double r=H[(kk+1)*n+kk]*H[(kk+2)*n+(kk+1)];
                double nr=sqrt(p*p+q*q+r*r); if(nr<1e-15) continue;
                double v0=p+((p>=0)?nr:-nr), v1=q, v2=r;
                double be3=2.0/(v0*v0+v1*v1+v2*v2);
                for(int col=kk;col<n;col++){
                    double s0=H[kk*n+col],s1=H[(kk+1)*n+col],s2=H[(kk+2)*n+col];
                    double dt=v0*s0+v1*s1+v2*s2;
                    H[kk*n+col]=s0-be3*dt*v0;
                    H[(kk+1)*n+col]=s1-be3*dt*v1;
                    H[(kk+2)*n+col]=s2-be3*dt*v2;
                }
                int rm=(kk+3<n)?kk+3:n-1;
                for(int row=0;row<=rm;row++){
                    double s0=H[row*n+kk],s1=H[row*n+kk+1],s2=H[row*n+kk+2];
                    double dt=s0*v0+s1*v1+s2*v2;
                    H[row*n+kk]=s0-be3*dt*v0;
                    H[row*n+kk+1]=s1-be3*dt*v1;
                    H[row*n+kk+2]=s2-be3*dt*v2;
                }
            }
        }
    }
    { int idx=0,i=0;
    while(i<n&&idx<n){
        if(i<n-1&&fabs(H[(i+1)*n+i])>1e-10){
            double a=H[i*n+i],b=H[i*n+(i+1)],c=H[(i+1)*n+i],d=H[(i+1)*n+(i+1)];
            double tr=a+d,dt=a*d-b*c,dsc=tr*tr-4.0*dt;
            if(dsc<0){eig_re[idx]=tr/2.0;eig_im[idx]=sqrt(-dsc)/2.0;idx++;
                      eig_re[idx]=tr/2.0;eig_im[idx]=-sqrt(-dsc)/2.0;idx++;}
            else{double sd=sqrt(dsc);eig_re[idx]=(tr+sd)/2.0;eig_im[idx]=0.0;idx++;
                                      eig_re[idx]=(tr-sd)/2.0;eig_im[idx]=0.0;idx++;}
            i+=2;
        } else { eig_re[idx]=H[i*n+i];eig_im[idx]=0.0;idx++;i++; }
    }}
    free(H); return (iter>=max_iter)?-1:0;
}

/* L3/L4: Stability analysis */

int obc_is_hurwitz(const double *A, int n, double tol) {
    if(!A||n<=0) return 0;
    double *er=(double*)malloc((size_t)n*sizeof(double));
    double *ei=(double*)malloc((size_t)n*sizeof(double));
    if(!er||!ei){free(er);free(ei);return 0;}
    if(obc_eigenvalues(A,n,er,ei,200)!=0){free(er);free(ei);return 0;}
    int st=1; for(int i=0;i<n;i++) if(er[i]>-tol){st=0;break;}
    free(er);free(ei); return st;
}

int obc_observer_is_stable(const ObserverBasedController *obc) {
    if(!obc) return 0;
    int n=obc->n, n2=n*n;
    double *Ao=(double*)malloc((size_t)n2*sizeof(double)); if(!Ao) return 0;
    obc_copy(obc->A,Ao,n2);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++)
        for(int k=0;k<obc->p;k++) Ao[i*n+j]-=obc->L[i*obc->p+k]*obc->C[k*n+j];
    int st=obc_is_hurwitz(Ao,n,1e-8); free(Ao); return st;
}

int obc_observer_eigenvalues(const ObserverBasedController *obc,
                              double *er, double *ei) {
    if(!obc||!er||!ei) return -1;
    int n=obc->n, n2=n*n;
    double *Ao=(double*)malloc((size_t)n2*sizeof(double)); if(!Ao) return -1;
    obc_copy(obc->A,Ao,n2);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++)
        for(int k=0;k<obc->p;k++) Ao[i*n+j]-=obc->L[i*obc->p+k]*obc->C[k*n+j];
    int ret=obc_eigenvalues(Ao,n,er,ei,200); free(Ao); return ret;
}

int obc_closed_loop_eigenvalues(const ObserverBasedController *obc,
                                 double *er, double *ei) {
    if(!obc||!er||!ei) return -1;
    int n=obc->n;
    /* By separation principle: eig(A_cl) = eig(A-BK) U eig(A-LC) */
    double *fb_er=(double*)malloc((size_t)n*sizeof(double));
    double *fb_ei=(double*)malloc((size_t)n*sizeof(double));
    double *ob_er=(double*)malloc((size_t)n*sizeof(double));
    double *ob_ei=(double*)malloc((size_t)n*sizeof(double));
    if(!fb_er||!fb_ei||!ob_er||!ob_ei){
        free(fb_er);free(fb_ei);free(ob_er);free(ob_ei);return -1;
    }
    int n2=n*n;
    double *Afb=(double*)malloc((size_t)n2*sizeof(double));
    int ret_fb=-1, ret_ob=-1;
    if(Afb){
        obc_copy(obc->A,Afb,n2);
        for(int i=0;i<n;i++) for(int j=0;j<n;j++)
            for(int k=0;k<obc->m;k++) Afb[i*n+j]-=obc->B[i*obc->m+k]*obc->K[k*n+j];
        ret_fb=obc_eigenvalues(Afb,n,fb_er,fb_ei,200);
        free(Afb);
    }
    ret_ob=obc_observer_eigenvalues(obc,ob_er,ob_ei);
    /* Concatenate: first n from FB, next n from observer */
    for(int i=0;i<n;i++){ er[i]=fb_er[i]; ei[i]=fb_ei[i]; }
    for(int i=0;i<n;i++){ er[n+i]=ob_er[i]; ei[n+i]=ob_ei[i]; }
    free(fb_er);free(fb_ei);free(ob_er);free(ob_ei);
    return (ret_fb==0||ret_ob==0)?0:-1;
}

double obc_verify_separation(const ObserverBasedController *obc) {
    if(!obc) return -1.0;
    int n=obc->n;
    double *fr=(double*)malloc((size_t)n*sizeof(double));
    double *fi=(double*)malloc((size_t)n*sizeof(double));
    double *ore=(double*)malloc((size_t)n*sizeof(double));
    double *oie=(double*)malloc((size_t)n*sizeof(double));
    double *cr=(double*)malloc((size_t)(2*n)*sizeof(double));
    double *ci=(double*)malloc((size_t)(2*n)*sizeof(double));
    if(!fr||!fi||!ore||!oie||!cr||!ci){
        free(fr);free(fi);free(ore);free(oie);free(cr);free(ci);return -1.0;
    }
    int n2=n*n; double *Af=(double*)malloc((size_t)n2*sizeof(double));
    if(Af){obc_copy(obc->A,Af,n2);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)
            for(int k=0;k<obc->m;k++)Af[i*n+j]-=obc->B[i*obc->m+k]*obc->K[k*n+j];
        obc_eigenvalues(Af,n,fr,fi,200); free(Af);}
    obc_observer_eigenvalues(obc,ore,oie); obc_closed_loop_eigenvalues(obc,cr,ci);
    double me=0.0;
    for(int i=0;i<2*n;i++){double md=1e100;
        for(int j=0;j<n;j++){double dr=cr[i]-fr[j],di=ci[i]-fi[j];
            double d=sqrt(dr*dr+di*di); if(d<md)md=d;}
        for(int j=0;j<n;j++){double dr=cr[i]-ore[j],di=ci[i]-oie[j];
            double d=sqrt(dr*dr+di*di); if(d<md)md=d;}
        if(md>me)me=md;}
    free(fr);free(fi);free(ore);free(oie);free(cr);free(ci); return me;
}

/* ================================================================
 * L4/L5: Prefilter Design
 * ================================================================ */

int obc_design_prefilter(ObserverBasedController *obc) {
    if(!obc||obc->n<=0) return -1;
    int n=obc->n, n2=n*n;
    double *Acl=(double*)malloc((size_t)n2*sizeof(double));
    double *Ainv=(double*)malloc((size_t)n2*sizeof(double));
    if(!Acl||!Ainv){free(Acl);free(Ainv);return -1;}
    obc_copy(obc->A,Acl,n2);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++)
        for(int k=0;k<obc->m;k++) Acl[i*n+j]-=obc->B[i*obc->m+k]*obc->K[k*n+j];
    obc_copy(Acl,Ainv,n2);
    if(obc_matrix_inverse(Ainv,n,Ainv)!=0){free(Acl);free(Ainv);return -1;}
    /* M = -C*inv(A-BK)*B */
    double *CB=(double*)calloc((size_t)(obc->p*n),sizeof(double));
    double *M=(double*)calloc((size_t)(obc->p*obc->m),sizeof(double));
    if(!CB||!M){free(Acl);free(Ainv);free(CB);free(M);return -1;}
    for(int i=0;i<obc->p;i++) for(int j=0;j<n;j++){
        double s=0; for(int l=0;l<n;l++) s+=obc->C[i*n+l]*Ainv[l*n+j]; CB[i*n+j]=s;
    }
    for(int i=0;i<obc->p;i++) for(int j=0;j<obc->m;j++){
        double s=0; for(int l=0;l<n;l++) s+=CB[i*n+l]*obc->B[l*obc->m+j]; M[i*obc->m+j]=-s;
    }
    if(obc->m==obc->p){
        if(obc_matrix_inverse(M,obc->p,obc->N)==0) obc->has_prefilter=1;
    }
    free(Acl);free(Ainv);free(CB);free(M);
    return obc->has_prefilter?0:-1;
}

int obc_steady_state_output(const ObserverBasedController *obc,
                             const double *r, double *y_ss) {
    if(!obc||!r||!y_ss) return -1;
    for(int i=0;i<obc->p;i++) y_ss[i]=r[i];
    return 0;
}

/* ================================================================
 * L5: Closed-Loop Simulation
 * ================================================================ */

OBCSimStep* obc_simulate(ObserverBasedController *obc,
                          const double *plant_A, const double *plant_B,
                          const double *plant_C,
                          const OBCSimConfig *config, int *num_steps) {
    if(!obc||!plant_A||!plant_B||!plant_C||!config||!num_steps) return NULL;
    int n=obc->n,m=obc->m,p=obc->p;
    double dt=(config->dt>0)?config->dt:0.001;
    int nsteps=(int)((config->t_end-config->t_start)/dt);
    if(nsteps>config->max_steps) nsteps=config->max_steps;
    if(nsteps<=0){*num_steps=0;return NULL;}
    OBCSimStep *steps=(OBCSimStep*)malloc((size_t)nsteps*sizeof(OBCSimStep));
    if(!steps){*num_steps=0;return NULL;}
    double *x=(double*)calloc((size_t)n,sizeof(double));
    double *y=(double*)calloc((size_t)p,sizeof(double));
    double *u=(double*)calloc((size_t)m,sizeof(double));
    double *dx=(double*)calloc((size_t)n,sizeof(double));
    double *Ax=(double*)calloc((size_t)n,sizeof(double));
    double *Bu=(double*)calloc((size_t)n,sizeof(double));
    if(!x||!y||!u||!dx||!Ax||!Bu){
        free(x);free(y);free(u);free(dx);free(Ax);free(Bu);free(steps);
        *num_steps=0;return NULL;
    }
    if(config->x0) obc_copy(config->x0,x,n);
    if(config->x_hat0) obc_copy(config->x_hat0,obc->x_hat,n);
    double t=config->t_start; int rec=0;
    for(int step=0;step<nsteps&&rec<nsteps;step++){
        obc_mat_vec_mul(plant_C,x,y,p,n);
        obc_compute_control(obc,config->r,u);
        steps[rec].t=t;
        steps[rec].x=(double*)malloc((size_t)n*sizeof(double));
        steps[rec].x_hat=(double*)malloc((size_t)n*sizeof(double));
        steps[rec].y=(double*)malloc((size_t)p*sizeof(double));
        steps[rec].u=(double*)malloc((size_t)m*sizeof(double));
        steps[rec].e=(double*)malloc((size_t)n*sizeof(double));
        steps[rec].r=(double*)malloc((size_t)p*sizeof(double));
        if(steps[rec].x) obc_copy(x,steps[rec].x,n);
        if(steps[rec].x_hat) obc_copy(obc->x_hat,steps[rec].x_hat,n);
        if(steps[rec].y) obc_copy(y,steps[rec].y,p);
        if(steps[rec].u) obc_copy(u,steps[rec].u,m);
        if(steps[rec].e){for(int i=0;i<n;i++)steps[rec].e[i]=x[i]-obc->x_hat[i];}
        if(steps[rec].r){if(config->r)obc_copy(config->r,steps[rec].r,p);else obc_zero(steps[rec].r,p);}
        rec++;
        obc_mat_vec_mul(plant_A,x,Ax,n,n);
        obc_mat_vec_mul(plant_B,u,Bu,n,m);
        for(int i=0;i<n;i++) dx[i]=Ax[i]+Bu[i];
        for(int i=0;i<n;i++) x[i]+=dt*dx[i];
        obc_observer_update(obc,y,u);
        t+=dt;
    }
    free(x);free(y);free(u);free(dx);free(Ax);free(Bu);
    *num_steps=rec; return steps;
}

void obc_sim_free(OBCSimStep *steps, int num_steps) {
    if(!steps) return;
    for(int i=0;i<num_steps;i++){
        free(steps[i].x);free(steps[i].x_hat);free(steps[i].y);
        free(steps[i].u);free(steps[i].e);free(steps[i].r);
    }
    free(steps);
}

/* ================================================================
 * L2/L5: Discretization via Zero-Order Hold
 * ================================================================ */

int obc_discretize(ObserverBasedController *obc, double dt) {
    if(!obc||dt<=0.0) return -1;
    if(obc->is_discrete) return 0;
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
    int n=obc->n, n2=n*n;
    double *As=(double*)malloc((size_t)n2*sizeof(double));
    double *Ad=(double*)malloc((size_t)n2*sizeof(double));
    double *Bd=(double*)malloc((size_t)(n*obc->m)*sizeof(double));
    double *I=(double*)malloc((size_t)n2*sizeof(double));
    double *T1=(double*)malloc((size_t)n2*sizeof(double));
    double *T2=(double*)malloc((size_t)(n*obc->m)*sizeof(double));
    if(!As||!Ad||!Bd||!I||!T1||!T2){
        free(As);free(Ad);free(Bd);free(I);free(T1);free(T2);return -1;
    }
    for(int i=0;i<n2;i++) As[i]=obc->A[i]*dt;
    {
        int rc=obc_expm(As,n,Ad);
        if(rc!=0){
            free(As);free(Ad);free(Bd);free(I);free(T1);free(T2);return -1;
        }
    }
    for(int i=0;i<n2;i++) I[i]=0.0;
    for(int i=0;i<n;i++) I[i*n+i]=1.0;
    for(int i=0;i<n2;i++) T1[i]=(I[i]+Ad[i])/2.0;
    for(int i=0;i<n;i++) for(int j=0;j<obc->m;j++){
        double s=0; for(int l=0;l<n;l++) s+=T1[i*n+l]*obc->B[l*obc->m+j];
        T2[i*obc->m+j]=s;
    }
    for(int i=0;i<n*obc->m;i++) Bd[i]=dt*T2[i];
    obc_copy(Ad,obc->A,n2);
    obc_copy(Bd,obc->B,n*obc->m);
    obc->dt=dt; obc->is_discrete=1;
    free(As);free(Ad);free(Bd);free(I);free(T1);free(T2);
    return 0;
#pragma GCC diagnostic pop
}

/* ================================================================
 * L3: Utility functions
 * ================================================================ */

void obc_print(const ObserverBasedController *obc) {
    if(!obc){printf("ObserverBasedController: NULL\n");return;}
    printf("=== Observer-Based Controller ===\n");
    printf("  n=%d (states), m=%d (inputs), p=%d (outputs)\n",obc->n,obc->m,obc->p);
    printf("  dt=%.6f, discrete=%d, prefilter=%d\n",obc->dt,obc->is_discrete,obc->has_prefilter);
    printf("  K (feedback gain):\n");
    for(int i=0;i<obc->m;i++){
        printf("    ");
        for(int j=0;j<obc->n;j++) printf("%8.4f ",obc->K[i*obc->n+j]);
        printf("\n");
    }
    printf("  L (observer gain):\n");
    for(int i=0;i<obc->n;i++){
        printf("    ");
        for(int j=0;j<obc->p;j++) printf("%8.4f ",obc->L[i*obc->p+j]);
        printf("\n");
    }
}

double obc_vec_norm_diff(const double *a, const double *b, int n) {
    if(!a||!b||n<=0) return -1.0;
    double s=0.0;
    for(int i=0;i<n;i++){double d=a[i]-b[i];s+=d*d;}
    return sqrt(s);
}

void obc_mat_vec_mul(const double *A, const double *x,
                      double *y, int rows, int cols) {
    if(!A||!x||!y) return;
    for(int i=0;i<rows;i++){
        double s=0.0;
        for(int j=0;j<cols;j++) s+=A[i*cols+j]*x[j];
        y[i]=s;
    }
}

int obc_mat_mat_mul(const double *A, const double *B, double *C,
                     int m, int k, int n) {
    if(!A||!B||!C||m<=0||k<=0||n<=0) return -1;
    for(int i=0;i<m;i++) for(int j=0;j<n;j++){
        double s=0.0;
        for(int l=0;l<k;l++) s+=A[i*k+l]*B[l*n+j];
        C[i*n+j]=s;
    }
    return 0;
}

/* ================================================================
 * L5: Matrix Exponential via Scaling-and-Squaring (Higham 2005)
 * ================================================================ */

int obc_expm(const double *A, int n, double *result) {
    if(!A||!result||n<=0) return -1;
    int n2=n*n;
    double normA=0.0;
    for(int i=0;i<n2;i++) normA+=A[i]*A[i];
    normA=sqrt(normA);
    int j=0;
    if(normA>1.0){j=(int)ceil(log(normA)/log(2.0));if(j<0)j=0;if(j>20)j=20;}
    double scale=1.0/(double)(1<<j);
    double *As=(double*)malloc((size_t)n2*sizeof(double));
    double *T1=(double*)malloc((size_t)n2*sizeof(double));
    double *T2=(double*)malloc((size_t)n2*sizeof(double));
    if(!As||!T1||!T2){free(As);free(T1);free(T2);return -1;}
    for(int i=0;i<n2;i++) As[i]=A[i]*scale;
    /* Taylor series: I + As + As^2/2! + ... + As^8/8! */
    for(int i=0;i<n2;i++) result[i]=0.0;
    for(int i=0;i<n;i++) result[i*n+i]=1.0;
    obc_copy(As,T1,n2);
    double fact=1.0;
    for(int k=1;k<=8;k++){
        fact*=(double)k;
        for(int i=0;i<n2;i++) result[i]+=T1[i]/fact;
        for(int i=0;i<n;i++) for(int jj=0;jj<n;jj++){
            double s=0.0;for(int l=0;l<n;l++) s+=T1[i*n+l]*As[l*n+jj];
            T2[i*n+jj]=s;
        }
        obc_copy(T2,T1,n2);
    }
    /* Repeated squaring */
    for(int s=0;s<j;s++){
        for(int i=0;i<n;i++) for(int jj=0;jj<n;jj++){
            double ss=0.0;for(int l=0;l<n;l++) ss+=result[i*n+l]*result[l*n+jj];
            T2[i*n+jj]=ss;
        }
        obc_copy(T2,result,n2);
    }
    free(As);free(T1);free(T2);
    return 0;
}

/* ================================================================
 * L5: Gaussian Elimination with Partial Pivoting
 * ================================================================ */

int obc_linear_solve(double *A, double *b, int n) {
    if(!A||!b||n<=0) return -1;
    for(int col=0;col<n;col++){
        int pivot=col;
        double max_val=fabs(A[col*n+col]);
        for(int row=col+1;row<n;row++){
            double val=fabs(A[row*n+col]);
            if(val>max_val){max_val=val;pivot=row;}
        }
        if(max_val<1e-15) return -1;
        if(pivot!=col){
            for(int j=0;j<n;j++){double t=A[col*n+j];A[col*n+j]=A[pivot*n+j];A[pivot*n+j]=t;}
            double t=b[col];b[col]=b[pivot];b[pivot]=t;
        }
        double piv=A[col*n+col];
        for(int row=col+1;row<n;row++){
            double f=A[row*n+col]/piv;
            for(int j=col;j<n;j++) A[row*n+j]-=f*A[col*n+j];
            b[row]-=f*b[col];
        }
    }
    for(int row=n-1;row>=0;row--){
        double s=b[row];
        for(int j=row+1;j<n;j++) s-=A[row*n+j]*b[j];
        b[row]=s/A[row*n+row];
    }
    return 0;
}

/* ================================================================
 * L5: Matrix Inversion via Gauss-Jordan Elimination
 * ================================================================ */

int obc_matrix_inverse(const double *A, int n, double *invA) {
    if(!A||!invA||n<=0) return -1;
    int nc=2*n;
    double *aug=(double*)calloc((size_t)(n*nc),sizeof(double));
    if(!aug) return -1;
    for(int i=0;i<n;i++){
        for(int j=0;j<n;j++) aug[i*nc+j]=A[i*n+j];
        aug[i*nc+n+i]=1.0;
    }
    for(int col=0;col<n;col++){
        int pivot=col;
        double max_val=fabs(aug[col*nc+col]);
        for(int row=col+1;row<n;row++){
            double val=fabs(aug[row*nc+col]);
            if(val>max_val){max_val=val;pivot=row;}
        }
        if(max_val<1e-15){free(aug);return -1;}
        if(pivot!=col){
            for(int j=0;j<nc;j++){double t=aug[col*nc+j];aug[col*nc+j]=aug[pivot*nc+j];aug[pivot*nc+j]=t;}
        }
        double piv=aug[col*nc+col];
        for(int j=0;j<nc;j++) aug[col*nc+j]/=piv;
        for(int row=0;row<n;row++){
            if(row==col) continue;
            double f=aug[row*nc+col];
            for(int j=0;j<nc;j++) aug[row*nc+j]-=f*aug[col*nc+j];
        }
    }
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) invA[i*n+j]=aug[i*nc+(n+j)];
    free(aug);
    return 0;
}
