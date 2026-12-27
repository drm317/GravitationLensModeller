#include "point_solver.h"
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

static double dot(Vec2 a,Vec2 b){return a.x*b.x+a.y*b.y;}
static double cross(Vec2 a,Vec2 b){return a.x*b.y-a.y*b.x;}
static Vec2 scale(Vec2 a,double k){return (Vec2){k*a.x,k*a.y};}
static Vec2 add(Vec2 a,Vec2 b){return (Vec2){a.x+b.x,a.y+b.y};}
static Vec2 M_apply(Lens l,Vec2 n){
    return (Vec2){(1-l.gamma1)*n.x-l.gamma2*n.y,
                  (1+l.gamma1)*n.y-l.gamma2*n.x};
}

bool lens_fermat(Lens l,Vec2 theta,Vec2 source,FermatPotential *out){
    if(!out||!lens_valid(l)||!isfinite(theta.x)||!isfinite(theta.y)||
       !isfinite(source.x)||!isfinite(source.y)) return false;
    Vec2 a={0,0};
    if((theta.x!=0||theta.y!=0)&&!lens_deflect(l,theta,&a)) return false;
    const double dx=theta.x-source.x,dy=theta.y-source.y;
    out->geometric=.5*(dx*dx+dy*dy);
    out->mass=dot(theta,a);
    out->shear=.5*l.gamma1*(theta.x*theta.x-theta.y*theta.y)+
        l.gamma2*theta.x*theta.y;
    out->total=out->geometric-out->mass-out->shear;
    return isfinite(out->total);
}

double lens_delay_days(double delta,double Ddt){
    if(!isfinite(delta)||!isfinite(Ddt)||Ddt<=0) return NAN;
    const double asec=acos(-1.)/(180.*3600.);
    return delta*Ddt*(3.0856775814913673e22/299792458./86400.)*asec*asec;
}

const char *image_type_name(ImageType type){
    switch(type){
        case IMAGE_MINIMUM:return "minimum";
        case IMAGE_SADDLE:return "saddle";
        case IMAGE_MAXIMUM:return "maximum";
        case IMAGE_CRITICAL:return "critical";
    }
    return "unknown";
}
const char *solve_status_name(SolveStatus status){
    switch(status){
        case SOLVE_OK:return "ok";
        case SOLVE_RING:return "einstein_ring";
        case SOLVE_UNRESOLVED:return "unresolved";
        case SOLVE_ERROR:return "error";
    }
    return "error";
}

typedef struct { Lens l; Vec2 beta; double size,tol; } Search;
/* F(phi)=cross(M*n,beta+alpha(n)). F'=... F''=...
 * SIE deflection derivative d(alpha(n))/dphi = K*t (t tangent to n).
 * Derivatives are used to split the search at extrema, catching close
 * root pairs at folds and close triples near cusps. */
static double angular(const Search *q,double phi,int order){
    const double c=cos(phi),s=sin(phi);
    const Vec2 n={c,s},t={-s,c};
    const Vec2 m=M_apply(q->l,n),mt=M_apply(q->l,t);
    Vec2 a;
    if(!lens_deflect(q->l,n,&a))return NAN;
    const Vec2 v=add(q->beta,a);
    const double F=cross(m,v);
    if(order==0)return F;
    const double qr=hypot(q->l.q*c,s),k=q->l.b*sqrt(q->l.q)/qr;
    if(order==1)return cross(mt,v)+k*cross(m,t);
    const double kp=-k*(1-q->l.q*q->l.q)*c*s/(qr*qr);
    return -F+2*k*cross(mt,t)+kp*cross(m,t)-k*cross(m,n);
}

static bool opposite(double a,double b){return (a<0&&b>0)||(a>0&&b<0);}

static double bisect(const Search *q,int order,double a,double b,double fa){
    for(int i=0;i<70;i++){
        const double m=a+(b-a)*.5;
        if(m==a||m==b) return m;
        const double fm=angular(q,m,order);
        if(!isfinite(fm)||fm==0)return m;
        if(opposite(fa,fm))b=m;
        else {a=m;fa=fm;}
    }
    return a+(b-a)*.5;
}

/* Append increasing angles, avoiding equivalent boundaries. */
static bool append(double *v,size_t *n,size_t cap,double x){
    if(*n&&fabs(x-v[*n-1])<8*DBL_EPSILON)return true;
    if(*n==cap)return false;
    v[(*n)++]=x;return true;
}

/* For F'', collect sign-changing roots over a regular mesh. A vanishing
 * even-multiplicity derivative does not divide monotonic intervals. */
static bool second_roots(const Search *q,int steps,double *v,size_t *n,size_t cap){
    const double tau=2*acos(-1.);
    double a=0,fa=angular(q,0,2);
    if(!isfinite(fa)||!append(v,n,cap,0))return false;
    for(int i=1;i<=steps;i++){
        double b=tau*i/steps,fb=angular(q,b,2);
        if(!isfinite(fb))return false;
        if(opposite(fa,fb)&&!append(v,n,cap,bisect(q,2,a,b,fa)))return false;
        if(fb==0&&!append(v,n,cap,b))return false;
        a=b;fa=fb;
    }
    return append(v,n,cap,tau);
}

/* On intervals separated by extrema, bracket at most one crossing.
 * Values indistinguishable from zero at a stationary boundary are treated
 * as a merged root. Exact periodic boundaries are also considered. */
static bool lower_roots(const Search *q,int order,const double *bounds,size_t nb,
                        double *v,size_t *n,size_t cap,bool partition){
    const double tau=2*acos(-1.);
    double a=bounds[0],fa=angular(q,a,order);
    if(!isfinite(fa))return false;
    if(partition||fabs(fa)<=q->tol)
        if(!append(v,n,cap,a))return false;
    for(size_t i=1;i<nb;i++){
        const double b=bounds[i],fb=angular(q,b,order);
        if(!isfinite(fb))return false;
        if(fabs(fa)>q->tol&&fabs(fb)>q->tol&&opposite(fa,fb))
            if(!append(v,n,cap,bisect(q,order,a,b,fa)))return false;
        if(fabs(fb)<=q->tol)
            if(!append(v,n,cap,b))return false;
        a=b;fa=fb;
    }
    if(partition)return append(v,n,cap,tau);
    /* 2pi == 0. */
    if(*n>1&&fabs(v[0])<1e-14&&fabs(v[*n-1]-tau)<1e-14)(*n)--;
    return true;
}

static bool add_image(const Search *q,Vec2 t,ImageSolution *out){
    LensEvaluation e;
    PointImage p={.theta=t};
    if(!lens_evaluate(q->l,t,&e)||!lens_fermat(q->l,t,q->beta,&p.fermat))return false;
    p.residual=hypot(e.beta.x-q->beta.x,e.beta.y-q->beta.y);
    /* A residual check also detects unresolved angular roots under extreme shear. */
    if(!isfinite(p.residual)||p.residual>2e-10*q->size){
        out->status=SOLVE_UNRESOLVED;return true;
    }
    for(size_t i=0;i<out->count;i++){
        Vec2 t0=out->images[i].theta;
        if(hypot(t.x-t0.x,t.y-t0.y)<=128*DBL_EPSILON*fmax(q->size,hypot(t.x,t.y)))
            return true;
    }
    if(out->count==LENS_MAX_IMAGES)return false;
    p.det=e.det;p.mu=e.mu;
    /* Critical within numerical tolerance: do not report a meaningless huge
     * signed value as a resolved magnification or parity. */
    if(fabs(e.det)<=1e-10){
        p.type=IMAGE_CRITICAL;p.mu=INFINITY;out->warnings|=SOLVER_NEAR_CAUSTIC;
        out->status=SOLVE_UNRESOLVED;
    }else if(e.det<0)p.type=IMAGE_SADDLE;
    else if(e.A.a11+e.A.a22>0)p.type=IMAGE_MINIMUM;
    else p.type=IMAGE_MAXIMUM;
    if(fabs(e.det)<1e-4)out->warnings|=SOLVER_NEAR_CAUSTIC;
    out->images[out->count++]=p;
    return true;
}

static int time_order(const void *a,const void *b){
    const PointImage *p=a,*q=b;
    if(p->fermat.total!=q->fermat.total)return p->fermat.total<q->fermat.total?-1:1;
    if(p->theta.x!=q->theta.x)return p->theta.x<q->theta.x?-1:1;
    return (p->theta.y>q->theta.y)-(p->theta.y<q->theta.y);
}

bool lens_solve_images(Lens l,Vec2 beta,int steps,ImageSolution *out){
    if(!out)return false;
    memset(out,0,sizeof *out);out->status=SOLVE_ERROR;
    if(!lens_valid(l)||!isfinite(beta.x)||!isfinite(beta.y)||steps<64||steps>1000000)return false;
    const double B=hypot(beta.x,beta.y);
    const double size=fmax(l.b,B);
    const Search q={l,beta,size>0?size:1,64*DBL_EPSILON*(size>0?size:1)};
    out->status=SOLVE_OK;
    if(l.b==0){
        const double d=1-l.gamma1*l.gamma1-l.gamma2*l.gamma2;
        const Vec2 t={((1+l.gamma1)*beta.x+l.gamma2*beta.y)/d,
                      (l.gamma2*beta.x+(1-l.gamma1)*beta.y)/d};
        if(!add_image(&q,t,out))goto fail;
    }else if(l.q==1&&l.gamma1==0&&l.gamma2==0){
        if(B==0){out->status=SOLVE_RING;out->ring_radius=l.b;return true;}
        const Vec2 n=scale(beta,1/B);
        if(!add_image(&q,scale(n,l.b+B),out))goto fail;
        if(B<l.b&&l.b-B>q.tol){
            if(!add_image(&q,scale(n,B-l.b),out))goto fail;
        }else if(fabs(B-l.b)<=q.tol){
            out->warnings|=SOLVER_NEAR_SINGULAR;
        }
    }else{
        const double tau=2*acos(-1.);
        /* Detect effectively isotropic/centered models which cannot be
         * resolved reliably with this floating-point angular condition. */
        double maxf=0;
        for(int k=0;k<32;k++)maxf=fmax(maxf,fabs(angular(&q,tau*k/32,0)));
        if(maxf<=8*q.tol){out->status=SOLVE_UNRESOLVED;out->warnings|=SOLVER_NEAR_CAUSTIC;return true;}
        const size_t cap=(size_t)steps+8;
        double *dd=malloc(cap*sizeof *dd),*d=malloc(cap*sizeof *d),*roots=malloc(cap*sizeof *roots);
        size_t ndd=0,nd=0,nr=0;
        bool ok=dd&&d&&roots&&second_roots(&q,steps,dd,&ndd,cap)&&
            lower_roots(&q,1,dd,ndd,d,&nd,cap,true)&&
            lower_roots(&q,0,d,nd,roots,&nr,cap,false);
        if(ok)for(size_t i=0;i<nr;i++){
            const double phi=roots[i];
            const Vec2 n={cos(phi),sin(phi)},m=M_apply(l,n);
            Vec2 a;
            if(!lens_deflect(l,n,&a)){ok=false;break;}
            const double r=dot(m,add(beta,a))/dot(m,m);
            if(!isfinite(r)){ok=false;break;}
            /* Negative r is the opposite ray, not this solution. The exact
             * singular origin is excluded from the image catalogue. */
            if(fabs(r)<=q.tol){out->warnings|=SOLVER_NEAR_SINGULAR;continue;}
            if(r>0&&!add_image(&q,scale(n,r),out)){ok=false;break;}
        }
        /* A close pair of stationary points could be missed by finite sampling
         * of F''. Flag sources within a conservative local caustic distance
         * diagnostic (chord approximation) for refinement. */
        if(ok){
            Vec2 t,b0;
            ok=lens_critical(l,0,&t,&b0);
            double min_dist=INFINITY;
            for(int i=1;ok&&i<=steps;i++){
                Vec2 b1;
                ok=lens_critical(l,tau*i/steps,&t,&b1);
                if(!ok)break;
                Vec2 v={b1.x-b0.x,b1.y-b0.y},w={beta.x-b0.x,beta.y-b0.y};
                const double vv=dot(v,v);
                double u=vv>0?dot(w,v)/vv:0;
                u=fmin(1,fmax(0,u));
                min_dist=fmin(min_dist,hypot(w.x-u*v.x,w.y-u*v.y));
                b0=b1;
            }
            if(min_dist<q.size*fmax(1e-7,8*tau*tau/((double)steps*steps)))
                out->warnings|=SOLVER_NEAR_CAUSTIC;
        }
        free(dd);free(d);free(roots);
        if(!ok)goto fail;
    }
    if(!out->count&&out->status==SOLVE_OK)out->status=SOLVE_UNRESOLVED;
    qsort(out->images,out->count,sizeof out->images[0],time_order);
    for(size_t i=0;i<out->count;i++)
        out->images[i].relative_fermat=out->images[i].fermat.total-out->images[0].fermat.total;
    return true;
fail:
    out->status=SOLVE_ERROR;
    return false;
}
