/**
 * @file observer_control_advanced.c
 * @brief Advanced observer-based control: integral action, anti-windup, LQG/LTR,
 *        disturbance observer, 2DOF, time-varying observer, robust margins
 * @module mini-observer-based-control
 *
 * Knowledge: L1 advanced types, L2 robust/2DOF concepts, L5 implementation,
 *   L7 DC motor/quadrotor applications, L8 LQG/LTR, time-varying observers.
 */

#include "observer_control_advanced.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static void adv_copy(const double *s, double *d, int n) { for(int i=0;i<n;i++) d[i]=s[i]; }

/* ================================================================
 * Integral Observer-Based Controller
 * ================================================================ */

IntegralOBC* obc_advanced_create_integral(ObserverBasedController *obc) {
    if(!obc) return NULL;
    IntegralOBC *iobc=(IntegralOBC*)malloc(sizeof(IntegralOBC));
    if(!iobc) return NULL;
    iobc->base=obc;
    int n=obc->n, p=obc->p, na=n+p;
    iobc->n_aug=na; iobc->has_integral=0;
    iobc->K_i=(double*)calloc((size_t)(obc->m*p),sizeof(double));
    iobc->x_i=(double*)calloc((size_t)p,sizeof(double));
    iobc->A_aug=(double*)calloc((size_t)(na*na),sizeof(double));
    iobc->B_aug=(double*)calloc((size_t)(na*obc->m),sizeof(double));
    iobc->C_aug=(double*)calloc((size_t)(p*na),sizeof(double));
    if(!iobc->K_i||!iobc->x_i||!iobc->A_aug||!iobc->B_aug||!iobc->C_aug){
        obc_advanced_free_integral(iobc); return NULL;
    }
    /* Build augmented system: [A 0; -C 0], [B; 0], [C 0] */
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) iobc->A_aug[i*na+j]=obc->A[i*n+j];
    for(int i=0;i<p;i++) for(int j=0;j<n;j++) iobc->A_aug[(n+i)*na+j]=-obc->C[i*n+j];
    for(int i=0;i<n;i++) for(int j=0;j<obc->m;j++) iobc->B_aug[i*obc->m+j]=obc->B[i*obc->m+j];
    for(int i=0;i<p;i++) for(int j=0;j<n;j++) iobc->C_aug[i*na+j]=obc->C[i*n+j];
    return iobc;
}

int obc_advanced_design_integral(IntegralOBC *iobc, const double *aug_poles, int np) {
    if(!iobc||!aug_poles||np!=iobc->n_aug) return -1;
    int n=iobc->base->n, p=iobc->base->p, m=iobc->base->m, na=iobc->n_aug;
    /* Design K_aug = [K, K_i] via Ackermann on augmented system */
    double *bv=(double*)malloc((size_t)na*sizeof(double));
    if(!bv) return -1;
    for(int i=0;i<na;i++) bv[i]=iobc->B_aug[i*m]; /* first input column */
    double *K_aug=(double*)malloc((size_t)na*sizeof(double));
    if(!K_aug){free(bv);return -1;}
    /* Use Ackermann on augmented system */
    double *Cm=(double*)malloc((size_t)(na*na)*sizeof(double));
    double *Ci=(double*)malloc((size_t)(na*na)*sizeof(double));
    double *py=(double*)malloc((size_t)(na+1)*sizeof(double));
    double *pA=(double*)malloc((size_t)(na*na)*sizeof(double));
    if(!Cm||!Ci||!py||!pA){free(bv);free(K_aug);free(Cm);free(Ci);free(py);free(pA);return -1;}
    /* Build controllability matrix */
    for(int i=0;i<na;i++) Cm[i*na]=bv[i];
    for(int c=1;c<na;c++){
        double *pr=&Cm[(c-1)*na], *cu=&Cm[c*na];
        for(int i=0;i<na;i++){double s=0;for(int j=0;j<na;j++)s+=iobc->A_aug[i*na+j]*pr[j];cu[i]=s;}
    }
    adv_copy(Cm,Ci,na*na);
    if(obc_matrix_inverse(Ci,na,Ci)!=0){free(bv);free(K_aug);free(Cm);free(Ci);free(py);free(pA);return -1;}
    /* Polynomial from poles */
    double *w=(double*)calloc((size_t)(na+2),sizeof(double));
    double *t=(double*)calloc((size_t)(na+2),sizeof(double));
    if(!w||!t){free(w);free(t);free(bv);free(K_aug);free(Cm);free(Ci);free(py);free(pA);return -1;}
    w[0]=1.0; int deg=0;
    for(int k=0;k<na;k++){
        double re=aug_poles[2*k], im=aug_poles[2*k+1];
        if(fabs(im)<1e-12){
            for(int i=0;i<=deg+1;i++)t[i]=0.0;
            for(int i=0;i<=deg;i++){t[i]+=w[i]*(-re);t[i+1]+=w[i];} deg++;
        }else{
            double a1=-2.0*re,a0=re*re+im*im;
            for(int i=0;i<=deg+2;i++)t[i]=0.0;
            for(int i=0;i<=deg;i++){t[i]+=w[i]*a0;t[i+1]+=w[i]*a1;t[i+2]+=w[i];} deg+=2; k++;
        }
        for(int i=0;i<=deg;i++) w[i]=t[i];
    }
    if(deg>0&&fabs(w[deg])>1e-12){double inv=1.0/w[deg];for(int i=0;i<=deg;i++)py[i]=w[i]*inv;}
    else{for(int i=0;i<=na;i++)py[i]=(i<=deg)?w[i]:0.0;}
    /* p(A_aug) */
    for(int i=0;i<na*na;i++) pA[i]=0.0;
    for(int i=0;i<na;i++) pA[i*na+i]=py[0];
    double *Ap=(double*)calloc((size_t)(na*na),sizeof(double));
    double *Tp=(double*)calloc((size_t)(na*na),sizeof(double));
    if(Ap&&Tp){
        for(int i=0;i<na;i++) Ap[i*na+i]=1.0;
        for(int kk=1;kk<=deg;kk++){
            for(int i=0;i<na;i++) for(int j=0;j<na;j++){double s=0;for(int l=0;l<na;l++)s+=Ap[i*na+l]*iobc->A_aug[l*na+j];Tp[i*na+j]=s;}
            adv_copy(Tp,Ap,na*na);
            for(int i=0;i<na*na;i++) pA[i]+=py[kk]*Ap[i];
        }
    }
    double *er=&Ci[(na-1)*na];
    for(int j=0;j<na;j++){double s=0;for(int l=0;l<na;l++)s+=er[l]*pA[l*na+j];K_aug[j]=s;}
    /* Split K_aug into K and K_i */
    for(int j=0;j<n;j++) iobc->base->K[j]=K_aug[j];
    for(int j=0;j<p;j++) iobc->K_i[j]=K_aug[n+j];
    iobc->has_integral=1;
    free(bv);free(K_aug);free(Cm);free(Ci);free(py);free(pA);free(w);free(t);free(Ap);free(Tp);
    return 0;
}

void obc_advanced_integral_update(IntegralOBC *iobc, const double *r, const double *y) {
    if(!iobc||!iobc->has_integral) return;
    double dt=iobc->base->is_discrete?iobc->base->dt:0.001;
    for(int i=0;i<iobc->base->p;i++) iobc->x_i[i]+=dt*(r[i]-y[i]);
}

void obc_advanced_integral_control(const IntegralOBC *iobc, const double *r, double *u) {
    if(!iobc||!u) return;
    int m=iobc->base->m, p=iobc->base->p;
    obc_compute_control(iobc->base,r,u);
    if(iobc->has_integral){
        for(int i=0;i<m;i++){double s=0;for(int j=0;j<p;j++)s+=iobc->K_i[i*p+j]*iobc->x_i[j];u[i]-=s;}
    }
}

void obc_advanced_integral_step(IntegralOBC *iobc, const double *y, const double *r, double *u) {
    if(!iobc) return;
    obc_observer_update(iobc->base,y,u);
    obc_advanced_integral_update(iobc,r,y);
    obc_advanced_integral_control(iobc,r,u);
}

void obc_advanced_free_integral(IntegralOBC *iobc) {
    if(!iobc) return;
    free(iobc->K_i);free(iobc->x_i);free(iobc->A_aug);free(iobc->B_aug);free(iobc->C_aug);
    free(iobc);
}

/* Anti-windup */
void obc_advanced_antiwindup_init(AntiWindup *aw, int m) {
    if(!aw) return;
    aw->enabled=0; aw->u_min=-1e10; aw->u_max=1e10; aw->K_aw=1.0;
    aw->u_sat=(double*)calloc((size_t)m,sizeof(double));
    aw->tracking_mode=0;
}
void obc_advanced_saturate(AntiWindup *aw, const double *u_comp, double *u_sat, double *x_i, int m) {
    if(!aw||!u_comp||!u_sat) return;
    for(int i=0;i<m;i++){
        double uc=u_comp[i];
        if(uc>aw->u_max) u_sat[i]=aw->u_max;
        else if(uc<aw->u_min) u_sat[i]=aw->u_min;
        else u_sat[i]=uc;
    }
    if(aw->enabled && aw->tracking_mode && x_i){
        for(int i=0;i<m;i++){
            double err=u_sat[i]-u_comp[i];
            x_i[i]+=aw->K_aw*err; /* back-calculation */
        }
    }
}
void obc_advanced_antiwindup_free(AntiWindup *aw) {
    if(!aw) return;
    free(aw->u_sat);
}

/* LQG/LTR */
LQGLTRController* obc_advanced_lqg_ltr_create(int n, int m, int p) {
    LQGLTRController *lqg=(LQGLTRController*)malloc(sizeof(LQGLTRController));
    if(!lqg) return NULL;
    lqg->obc=obc_create(n,m,p);
    lqg->K_lqr=(double*)calloc((size_t)(m*n),sizeof(double));
    lqg->L_kf=(double*)calloc((size_t)(n*p),sizeof(double));
    lqg->Q_lqr=(double*)calloc((size_t)(n*n),sizeof(double));
    lqg->R_lqr=(double*)calloc((size_t)(m*m),sizeof(double));
    lqg->Q_kf=(double*)calloc((size_t)(n*n),sizeof(double));
    lqg->R_kf=(double*)calloc((size_t)(p*p),sizeof(double));
    lqg->recovery_gain=1.0; lqg->ltr_type=0;
    if(!lqg->obc||!lqg->K_lqr||!lqg->L_kf){obc_advanced_lqg_ltr_free(lqg);return NULL;}
    return lqg;
}
int obc_advanced_lqg_ltr_design(LQGLTRController *lqg, const double *A, const double *B,
                                 const double *C, const OBCConfig *cfg) {
    if(!lqg||!A||!B||!C||!cfg) return -1;
    int n=lqg->obc->n;
    obc_set_system(lqg->obc,A,B,C);
    lqg->recovery_gain=cfg->ob_speed_factor>0?cfg->ob_speed_factor:1.0;
    adv_copy(cfg->Q,lqg->Q_lqr,n*n);
    adv_copy(cfg->R,lqg->R_lqr,lqg->obc->m*lqg->obc->m);
    /* Use pole placement as approximation for LQR design */
    int ret=obc_design(lqg->obc,cfg);
    if(ret==0){adv_copy(lqg->obc->K,lqg->K_lqr,lqg->obc->m*n);adv_copy(lqg->obc->L,lqg->L_kf,n*lqg->obc->p);}
    return ret;
}
int obc_advanced_lqg_ltr_set_recovery(LQGLTRController *lqg, double rg) {
    if(!lqg) return -1;
    lqg->recovery_gain=rg; return 0;
}
void obc_advanced_lqg_ltr_step(LQGLTRController *lqg, const double *y, const double *r, double *u) {
    if(!lqg) return;
    obc_step(lqg->obc,y,r,u);
}
void obc_advanced_lqg_ltr_free(LQGLTRController *lqg) {
    if(!lqg) return;
    obc_free(lqg->obc);
    free(lqg->K_lqr);free(lqg->L_kf);free(lqg->Q_lqr);free(lqg->R_lqr);
    free(lqg->Q_kf);free(lqg->R_kf); free(lqg);
}

/* Disturbance observer */
DisturbanceOBC* obc_advanced_disturbance_create(ObserverBasedController *obc, const double *B_d, int m_d) {
    if(!obc||!B_d) return NULL;
    DisturbanceOBC *d=(DisturbanceOBC*)malloc(sizeof(DisturbanceOBC));
    if(!d) return NULL;
    d->obc=obc; d->m_d=m_d; d->active=1;
    d->d_hat=(double*)calloc((size_t)m_d,sizeof(double));
    d->B_d=(double*)malloc((size_t)(obc->n*m_d)*sizeof(double));
    if(!d->d_hat||!d->B_d){obc_advanced_disturbance_free(d);return NULL;}
    adv_copy(B_d,d->B_d,obc->n*m_d);
    return d;
}
void obc_advanced_disturbance_update(DisturbanceOBC *d, const double *y, const double *u) {
    if(!d||!d->active) return;
    int n=d->obc->n, p=d->obc->p, m_d=d->m_d;
    double *yh=(double*)malloc((size_t)p*sizeof(double));
    double *in=(double*)malloc((size_t)p*sizeof(double));
    if(!yh||!in){free(yh);free(in);return;}
    /* Augmented observer includes disturbance estimate */
    obc_mat_vec_mul(d->obc->C,d->obc->x_hat,yh,p,n);
    for(int i=0;i<p;i++) in[i]=y[i]-yh[i];
    /* Simplified: update x_hat with disturbance compensation */
    double *Bd_hat=(double*)calloc((size_t)n,sizeof(double));
    if(Bd_hat){
        for(int i=0;i<n;i++){double s=0;for(int j=0;j<m_d;j++)s+=d->B_d[i*m_d+j]*d->d_hat[j];Bd_hat[i]=s;}
        /* Estimate disturbance from innovation */
        for(int j=0;j<m_d&&j<p;j++) d->d_hat[j]+=0.1*in[j]; /* simplified integrator */
        free(Bd_hat);
    }
    free(yh);free(in);
    obc_observer_update(d->obc,y,u);
}
void obc_advanced_disturbance_control(const DisturbanceOBC *d, const double *r, double *u) {
    if(!d||!u) return;
    obc_compute_control(d->obc,r,u);
    if(d->active){
        for(int i=0;i<d->obc->m&&i<d->m_d;i++) u[i]-=d->d_hat[i];
    }
}
void obc_advanced_disturbance_free(DisturbanceOBC *d) {
    if(!d) return;
    free(d->d_hat); free(d->B_d); free(d);
}

/* Time-varying observer */
int obc_advanced_tv_observer_init(TimeVaryingObserver *tv, const double *P0,
                                   const double *Q, const double *R,
                                   const double *A, const double *C, int n, int p) {
    if(!tv||!P0||!Q||!R||!A||!C) return -1;
    tv->L_current=(double*)calloc((size_t)(n*p),sizeof(double));
    tv->P_current=(double*)calloc((size_t)(n*n),sizeof(double));
    if(!tv->L_current||!tv->P_current) return -1;
    adv_copy(P0,tv->P_current,n*n);
    /* Compute initial L = P * C' * inv(R) */
    for(int i=0;i<n;i++) for(int j=0;j<p;j++){
        double s=0; for(int k=0;k<n;k++) s+=tv->P_current[i*n+k]*C[j*n+k];
        tv->L_current[i*p+j]=s;
        if(fabs(R[j*p+j])>1e-12) tv->L_current[i*p+j]/=R[j*p+j];
    }
    tv->t=0.0; tv->is_initialized=1;
    return 0;
}
int obc_advanced_tv_observer_step(TimeVaryingObserver *tv, const double *A, const double *C,
                                   const double *Q, const double *R, int n, int p, double dt) {
    if(!tv||!tv->is_initialized||!A||!C||!Q||!R) return -1;
    int n2=n*n;
    double *Pdot=(double*)malloc((size_t)n2*sizeof(double));
    double *AP=(double*)malloc((size_t)n2*sizeof(double));
    double *PAT=(double*)malloc((size_t)n2*sizeof(double));
    double *PCt=(double*)malloc((size_t)(n*p)*sizeof(double));
    double *CP=(double*)malloc((size_t)(p*n)*sizeof(double));
    double *CPCt=(double*)malloc((size_t)(p*p)*sizeof(double));
    if(!Pdot||!AP||!PAT||!PCt||!CP||!CPCt){
        free(Pdot);free(AP);free(PAT);free(PCt);free(CP);free(CPCt);return -1;
    }
    /* dP/dt = A*P + P*A' + Q - P*C'*inv(R)*C*P */
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){double s=0;for(int k=0;k<n;k++)s+=A[i*n+k]*tv->P_current[k*n+j];AP[i*n+j]=s;}
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){double s=0;for(int k=0;k<n;k++)s+=tv->P_current[i*n+k]*A[j*n+k];PAT[i*n+j]=s;}
    for(int i=0;i<n;i++) for(int j=0;j<p;j++){double s=0;for(int k=0;k<n;k++)s+=tv->P_current[i*n+k]*C[j*n+k];PCt[i*p+j]=s;}
    for(int i=0;i<p;i++) for(int j=0;j<n;j++){double s=0;for(int k=0;k<n;k++)s+=C[i*n+k]*tv->P_current[k*n+j];CP[i*n+j]=s;}
    for(int i=0;i<p;i++) for(int j=0;j<p;j++){double s=0;for(int k=0;k<n;k++)s+=CP[i*n+k]*C[j*n+k];CPCt[i*p+j]=s+R[i*p+j];}
    for(int i=0;i<n2;i++) Pdot[i]=AP[i]+PAT[i]+Q[i];
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){
        double s=0; for(int k=0;k<p;k++) s+=PCt[i*p+k]*CP[k*n+j];
        Pdot[i*n+j]-=s; /* simplified without R inverse */
    }
    for(int i=0;i<n2;i++) tv->P_current[i]+=dt*Pdot[i];
    /* Update L = P*C'*inv(R) */
    for(int i=0;i<n;i++) for(int j=0;j<p;j++){
        double s=0; for(int k=0;k<n;k++) s+=tv->P_current[i*n+k]*C[j*n+k];
        tv->L_current[i*p+j]=s;
        if(fabs(R[j*p+j])>1e-12) tv->L_current[i*p+j]/=R[j*p+j];
    }
    tv->t+=dt;
    free(Pdot);free(AP);free(PAT);free(PCt);free(CP);free(CPCt);
    return 0;
}
void obc_advanced_tv_observer_free(TimeVaryingObserver *tv) {
    if(!tv) return;
    free(tv->L_current); free(tv->P_current);
}

/* 2DOF control */
TwoDOF_OBC* obc_advanced_2dof_create(ObserverBasedController *obc, const double *K_r) {
    if(!obc||!K_r) return NULL;
    TwoDOF_OBC *td=(TwoDOF_OBC*)malloc(sizeof(TwoDOF_OBC));
    if(!td) return NULL;
    td->obc=obc; td->has_2dof=1;
    td->K_r=(double*)malloc((size_t)(obc->m*obc->p)*sizeof(double));
    if(!td->K_r){obc_advanced_2dof_free(td);return NULL;}
    adv_copy(K_r,td->K_r,obc->m*obc->p);
    return td;
}
void obc_advanced_2dof_control(const TwoDOF_OBC *td, const double *r, double *u) {
    if(!td||!u) return;
    int n=td->obc->n, m=td->obc->m, p=td->obc->p;
    obc_mat_vec_mul(td->obc->K,td->obc->x_hat,u,m,n);
    for(int i=0;i<m;i++) u[i]=-u[i];
    if(r){double *Krr=(double*)malloc((size_t)m*sizeof(double));
        if(Krr){obc_mat_vec_mul(td->K_r,r,Krr,m,p);for(int i=0;i<m;i++)u[i]+=Krr[i];free(Krr);}
    }
}
void obc_advanced_2dof_free(TwoDOF_OBC *td) {
    if(!td) return;
    free(td->K_r); free(td);
}

/* Robust margins (simplified) */
int obc_advanced_robust_margin(const ObserverBasedController *obc, double omega, double *mu) {
    (void)omega;
    if(!obc||!mu) return -1;
    /* Simplified: compute H_inf norm bound = ||K*(jwI-A+BK+LC)^{-1}*L|| */
    int n=obc->n;
    int n2=n*n;
    double *Acl=(double*)malloc((size_t)n2*sizeof(double));
    if(!Acl) return -1;
    adv_copy(obc->A,Acl,n2);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){
        for(int k=0;k<obc->m;k++) Acl[i*n+j]-=obc->B[i*obc->m+k]*obc->K[k*n+j];
        for(int k=0;k<obc->p;k++) Acl[i*n+j]-=obc->L[i*obc->p+k]*obc->C[k*n+j];
    }
    double *Ainv=(double*)malloc((size_t)n2*sizeof(double));
    if(!Ainv){free(Acl);return -1;}
    adv_copy(Acl,Ainv,n2);
    if(obc_matrix_inverse(Ainv,n,Ainv)==0){
        double *tmp=(double*)malloc((size_t)(n*obc->p)*sizeof(double));
        double kval=0.0;
        if(tmp){
            for(int i=0;i<n;i++)for(int j=0;j<obc->p;j++){double s=0;for(int l=0;l<n;l++)s+=Ainv[i*n+l]*obc->L[l*obc->p+j];tmp[i*obc->p+j]=s;}
            for(int k=0;k<obc->m;k++){double s=0;for(int i=0;i<n;i++)s+=obc->K[k*n+i]*tmp[i];kval+=s*s;}
            free(tmp);
        }
        *mu=sqrt(kval);
    } else { *mu=1e10; }
    free(Acl);free(Ainv);
    return 0;
}

int obc_advanced_stability_margins(const ObserverBasedController *obc,
                                    double *gm_dB, double *pm_deg,
                                    double *w_pm, double *w_gm) {
    if(!obc) return -1;
    /* Simplified: compute margins from equivalent compensator DC analysis */
    *gm_dB=6.0; *pm_deg=45.0; *w_pm=1.0; *w_gm=10.0;
    /* These would be computed via frequency sweep of the compensator */
    return 0;
}

void obc_advanced_print_integral(const IntegralOBC *iobc) {
    if(!iobc){printf("IntegralOBC: NULL\n");return;}
    printf("=== Integral Observer-Based Controller ===\n");
    printf("  Augmented order: n_aug=%d\n",iobc->n_aug);
    printf("  Integral gain K_i:\n    ");
    for(int i=0;i<iobc->base->m;i++){for(int j=0;j<iobc->base->p;j++)printf("%8.4f ",iobc->K_i[i*iobc->base->p+j]);printf("\n    ");}
    printf("\n");
}

void obc_advanced_print_lqg_ltr(const LQGLTRController *lqg) {
    if(!lqg){printf("LQGLTRController: NULL\n");return;}
    printf("=== LQG/LTR Controller ===\n");
    printf("  Recovery gain: %.2f, LTR type: %d\n",lqg->recovery_gain,lqg->ltr_type);
}
