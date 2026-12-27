/* Reproduction of Marlow et al. 1999, AJ 118, 654-658, Tables 2,4,5.
 * DOI 10.1086/300987. Independent C11 calculation using Strong Lens v3. */
#include "point_solver.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>

#define NP 7
#define NR 11
#define NIMG 4
#define C_KMS 299792.458
#define H0 100.0 /* h=1; time delays reported in h^-1 days */

typedef struct { double b,q,pa,cx,cy,sx,sy; } Model;
typedef struct { double e,n,flux,pe,pn,mu,delay; } Datum;
/* East/North offsets in arcsec; MERLIN 5 GHz observed fluxes in mJy;
 * comparison predictions transcribed as numerical facts from Tables 2 and 5. */
static const Datum obs[NIMG]={
    {0,0,17.0,.0039,.0056,8.20,.48},
    {-.0726,.0480,9.7,-.0753,.0436,-7.64,.49},
    {-.4117,-.0280,8.3,-.4127,-.0322,2.78,0},
    {-.1619,-.3680,1.3,-.1604,-.3664,-.50,2.73}
};
static const char labels[]="ABCD";
static double rad(void){return acos(-1.)/180.;}
static double chi(double z){return 2*C_KMS/H0*(1-1/sqrt(1+z));}
static double ddt(double zl,double zs){return chi(zl)*chi(zs)/(chi(zs)-chi(zl));}
static double angular_b(double sigma,double zl,double zs){
    return 4*acos(-1.)*pow(sigma/C_KMS,2)*(1-chi(zl)/chi(zs))*3600/rad();
}
static double sigma_from_b(double b,double zl,double zs){
    return C_KMS*sqrt(b*rad()/3600/(4*acos(-1.)*(1-chi(zl)/chi(zs))));
}
/* PA is measured East of North. Major axis is x in the local C frame.
 * Orthonormal major (sin PA,cos PA) and minor (-cos PA,sin PA) directions. */
static Vec2 local(Model m,Vec2 p){
    double s=sin(m.pa*rad()),c=cos(m.pa*rad());
    double x=p.x-m.cx,y=p.y-m.cy;
    return (Vec2){s*x+c*y,-c*x+s*y};
}
static Vec2 sky(Model m,Vec2 p){
    double s=sin(m.pa*rad()),c=cos(m.pa*rad());
    return (Vec2){m.cx+s*p.x-c*p.y,m.cy+c*p.x+s*p.y};
}
static Lens mass(Model m){return (Lens){m.b,m.q,0,0};}
typedef struct { Vec2 pos; PointImage p; } Image;
typedef struct { Image a[NIMG]; double res[NR],chi_pos,chi_flux; } Evaluation;
static double norm2(double *v,int n){double s=0;for(int i=0;i<n;i++)s+=v[i]*v[i];return s;}

static bool evaluate(Model m,Evaluation *out){
    Lens l=mass(m); ImageSolution s;
    if(!lens_valid(l)||m.b<.05||m.b>1||!isfinite(m.pa)||
       !lens_solve_images(l,local(m,(Vec2){m.sx,m.sy}),1024,&s) ||
       s.count!=4||s.status!=SOLVE_OK) return false;
    Vec2 pos[4];
    for(int i=0;i<4;i++)pos[i]=sky(m,s.images[i].theta);
    /* Match by position globally rather than by arrival time or brightness.
       Exhaustive assignment of four images; never re-use an image. */
    int best[4]={0}; double cost=INFINITY;
    for(int a=0;a<4;a++)for(int b=0;b<4;b++)if(b!=a)
        for(int c=0;c<4;c++)if(c!=a&&c!=b)for(int d=0;d<4;d++)if(d!=a&&d!=b&&d!=c){
            int p[4]={a,b,c,d};double v=0;
            for(int i=0;i<4;i++)v+=pow(pos[p[i]].x-obs[i].e,2)+pow(pos[p[i]].y-obs[i].n,2);
            if(v<cost){cost=v;memcpy(best,p,sizeof best);}
        }
    memset(out,0,sizeof *out);
    for(int i=0;i<4;i++){
        out->a[i]=(Image){pos[best[i]],s.images[best[i]]};
        out->res[2*i]=(pos[best[i]].x-obs[i].e)/.005;
        out->res[2*i+1]=(pos[best[i]].y-obs[i].n)/.005;
    }
    if(out->a[0].p.mu<=0||out->a[1].p.mu>=0||out->a[2].p.mu<=0||out->a[3].p.mu>=0)return false;
    for(int i=1;i<4;i++){
        double r=obs[i].flux/obs[0].flux;
        double rmodel=fabs(out->a[i].p.mu/out->a[0].p.mu);
        /* Eq. 1 is diagonal in ratios. Propagate independent 20% errors on
         * both flux densities; ignore covariance from common denominator.
         * This interpretation reproduces the paper's rounded chi^2/dof. */
        out->res[7+i]=(rmodel-r)/(sqrt(2.)*.2*r);
    }
    out->chi_pos=norm2(out->res,8);
    out->chi_flux=norm2(out->res+8,3);
    return true;
}

/* Scaled parameter coordinates make LM finite differences well conditioned:
 * b, centre and source in units of .1 arcsec, angle in 10 degree units. */
static void pack(Model m,double x[NP]){
    x[0]=m.b/.1;x[1]=m.q;x[2]=m.pa/10;x[3]=m.cx/.1;
    x[4]=m.cy/.1;x[5]=m.sx/.1;x[6]=m.sy/.1;
}
static Model unpack(const double x[NP]){
    return (Model){.1*x[0],x[1],10*x[2],.1*x[3],.1*x[4],.1*x[5],.1*x[6]};
}
static bool solve_linear(double a[NP][NP+1],double x[NP]){
    for(int i=0;i<NP;i++){
        int p=i;for(int j=i+1;j<NP;j++)if(fabs(a[j][i])>fabs(a[p][i]))p=j;
        if(fabs(a[p][i])<1e-20)return false;
        for(int k=i;k<=NP;k++){double t=a[i][k];a[i][k]=a[p][k];a[p][k]=t;}
        double pivot=a[i][i];for(int k=i;k<=NP;k++)a[i][k]/=pivot;
        for(int j=0;j<NP;j++)if(j!=i){
            double v=a[j][i];for(int k=i;k<=NP;k++)a[j][k]-=v*a[i][k];
        }
    }
    for(int i=0;i<NP;i++)x[i]=a[i][NP];
    return true;
}
/* Local Levenberg-Marquardt image-plane least squares from Table 4.
 * This deliberately does not use Table 5 as a fitting target. */
static bool fit(Model seed,Model *best,Evaluation *ev,int *iterations){
    double x[NP];pack(seed,x);
    if(!evaluate(seed,ev))return false;
    double cost=norm2(ev->res,NR),lambda=1e-3;
    int i;
    for(i=0;i<150;i++){
        double J[NR][NP];
        for(int j=0;j<NP;j++){
            double v=x[j],h=1e-5*fmax(1.,fabs(v));
            x[j]=v+h;Evaluation ep,em;bool p=evaluate(unpack(x),&ep);
            x[j]=v-h;bool m=evaluate(unpack(x),&em);x[j]=v;
            if(!p||!m)return false;
            for(int k=0;k<NR;k++)J[k][j]=(ep.res[k]-em.res[k])/(2*h);
        }
        double a[NP][NP+1]={{0}},dx[NP],trial[NP];
        for(int j=0;j<NP;j++)for(int k=0;k<NR;k++){
            a[j][NP]-=J[k][j]*ev->res[k];
            for(int l=0;l<NP;l++)a[j][l]+=J[k][j]*J[k][l];
        }
        if(norm2((double[NP]){a[0][NP],a[1][NP],a[2][NP],a[3][NP],a[4][NP],a[5][NP],a[6][NP]},NP)<1e-12)break;
        for(int j=0;j<NP;j++)a[j][j]+=lambda*fmax(a[j][j],1.);
        if(!solve_linear(a,dx))return false;
        for(int j=0;j<NP;j++)trial[j]=x[j]+dx[j];
        Evaluation next;
        if(evaluate(unpack(trial),&next)&&norm2(next.res,NR)<cost){
            double change=cost-norm2(next.res,NR);
            memcpy(x,trial,sizeof x);*ev=next;cost=norm2(ev->res,NR);
            lambda=fmax(1e-10,lambda*.25);
            if(change<1e-12*(1+cost))break;
        }else{
            lambda*=10;
            if(lambda>1e13)return false;
        }
    }
    *best=unpack(x);*iterations=i+1;
    return i<150;
}

static FILE *file(const char *prefix,const char *suffix){
    char path[4096];int n=snprintf(path,sizeof path,"%s%s",prefix,suffix);
    if(n<0||(size_t)n>=sizeof path)return NULL;
    FILE *f=fopen(path,"w");if(!f)perror(path);return f;
}
static bool end(FILE *f){if(!f)return false;bool ok=!ferror(f);return fclose(f)==0&&ok;}

static void display(const char *title,Model m,Evaluation e){
    printf("\n%s\nb=%.9f arcsec q=%.7f PA=%.6f deg sigma=%.6f km/s\n",title,m.b,m.q,m.pa,sigma_from_b(m.b,.5,1.5));
    printf("Lens (E,N)=(%.7f, %.7f)  source=(%.7f, %.7f) arcsec\n",m.cx,m.cy,m.sx,m.sy);
    printf("chi2_pos=%.5f chi2_flux=%.5f chi2/dof=%.6f\n",e.chi_pos,e.chi_flux,(e.chi_pos+e.chi_flux)/4);
    for(int i=0;i<4;i++)printf("%c  (% .7f, % .7f)  mu=% .5f  delay=%.5f h^-1 d  ratio=%.5f\n",
        labels[i],e.a[i].pos.x,e.a[i].pos.y,e.a[i].p.mu,lens_delay_days(e.a[i].p.relative_fermat,ddt(.5,1.5)),
        fabs(e.a[i].p.mu/e.a[0].p.mu));
}

static bool catalogue(const char *prefix,Evaluation pub,Evaluation refit){
    FILE *f=file(prefix,"_images.csv");if(!f)return false;
    fputs("image,observed_east_arcsec,observed_north_arcsec,observed_flux_mjy,paper_east_arcsec,paper_north_arcsec,paper_mu,paper_delay_h_inv_days,table4_east_arcsec,table4_north_arcsec,table4_mu,table4_delay_h_inv_days,table4_residual_mas,refit_east_arcsec,refit_north_arcsec,refit_mu,refit_delay_h_inv_days,refit_residual_mas,observed_ratio,paper_ratio,table4_ratio,refit_ratio,table4_delay_alt_h_inv_days,refit_delay_alt_h_inv_days\n",f);
    for(int i=0;i<4;i++){
        Image a=pub.a[i],b=refit.a[i];Datum d=obs[i];
        fprintf(f,"%c,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n",
          labels[i],d.e,d.n,d.flux,d.pe,d.pn,d.mu,d.delay,a.pos.x,a.pos.y,a.p.mu,lens_delay_days(a.p.relative_fermat,ddt(.5,1.5)),
          1000*hypot(a.pos.x-d.pe,a.pos.y-d.pn),b.pos.x,b.pos.y,b.p.mu,lens_delay_days(b.p.relative_fermat,ddt(.5,1.5)),
          1000*hypot(b.pos.x-d.pe,b.pos.y-d.pn),d.flux/obs[0].flux,fabs(d.mu/obs[0].mu),fabs(a.p.mu/pub.a[0].p.mu),
          fabs(b.p.mu/refit.a[0].p.mu),lens_delay_days(a.p.relative_fermat,ddt(1,3)),lens_delay_days(b.p.relative_fermat,ddt(1,3)));
    }
    return end(f);
}
static bool parameters(const char *prefix,Model pub,Evaluation pe,Model refit,Evaluation re,int iterations){
    FILE *f=file(prefix,"_parameters.csv");if(!f)return false;
    fputs("model,b_arcsec,axis_ratio,pa_deg,lens_east_arcsec,lens_north_arcsec,source_east_arcsec,source_north_arcsec,sigma_kms_z05_15,sigma_kms_z1_3,chi2_position,chi2_flux,chi2_dof,iterations\n",f);
    Model m[2]={pub,refit};Evaluation e[2]={pe,re};
    for(int i=0;i<2;i++)fprintf(f,"%s,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%d\n",
        i?"refit":"table4",m[i].b,m[i].q,m[i].pa,m[i].cx,m[i].cy,m[i].sx,m[i].sy,
        sigma_from_b(m[i].b,.5,1.5),sigma_from_b(m[i].b,1,3),e[i].chi_pos,e[i].chi_flux,
        (e[i].chi_pos+e[i].chi_flux)/4,i?iterations:0);
    return end(f);
}
/* Produce sky-coordinate critical curve, caustic and pseudo-caustic; both
 * lens and source plane use the MERLIN A reference origin. */
static bool curves(const char *prefix,const char *tag,Model m){
    char suffix[80];snprintf(suffix,sizeof suffix,"_%s_curves.csv",tag);
    FILE *f=file(prefix,suffix);if(!f)return false;
    fputs("phi_rad,critical_east_arcsec,critical_north_arcsec,caustic_east_arcsec,caustic_north_arcsec,pseudo_east_arcsec,pseudo_north_arcsec\n",f);
    for(int i=0;i<=1440;i++){
        double phi=2*acos(-1.)*i/1440; Vec2 a,b,c;
        if(!lens_critical(mass(m),phi,&a,&b)||!lens_pseudocaustic(mass(m),phi,&c)){end(f);return false;}
        a=sky(m,a);b=sky(m,b);c=sky(m,c);
        fprintf(f,"%.15g,%.15g,%.15g,%.15g,%.15g,%.15g,%.15g\n",phi,a.x,a.y,b.x,b.y,c.x,c.y);
    }
    return end(f);
}
static bool surface(const char *prefix,Model m){
    FILE *f=file(prefix,"_refit_fermat.csv");if(!f)return false;
    fputs("east_arcsec,north_arcsec,fermat_arcsec2\n",f);
    const int N=240;
    for(int j=0;j<N;j++)for(int i=0;i<N;i++){
        Vec2 t={m.cx+(.5+i-N*.5)*.9/N,m.cy+(N*.5-j-.5)*.9/N};
        FermatPotential p;
        if(!lens_fermat(mass(m),local(m,t),local(m,(Vec2){m.sx,m.sy}),&p)){end(f);return false;}
        fprintf(f,"%.12g,%.12g,%.15g\n",t.x,t.y,p.total);
    }
    return end(f);
}
int main(int argc,char **argv){
    if(argc>2){fprintf(stderr,"Usage: %s [output-prefix]\n",argv[0]);return EXIT_FAILURE;}
    const char *prefix=argc==2?argv[1]:"b1555";
    Model pub={angular_b(133.394,.5,1.5),.4543,1.9689,-.1651,-.2403,-.1801,-.1532};
    Model refit;Evaluation p,e;int iterations;
    if(!evaluate(pub,&p)||!fit(pub,&refit,&e,&iterations)){fputs("Model calculation or fit failed\n",stderr);return EXIT_FAILURE;}
    printf("EdS cosmology: H0=100 h, Ddt=%.8f h^-1 Mpc (z_l=.5,z_s=1.5), alternate %.8f (1,3)\n",ddt(.5,1.5),ddt(1,3));
    display("Direct forward calculation from Table 4",pub,p);
    display("Independent local image-plane fit to Table 2",refit,e);
    printf("Refit iterations: %d\n",iterations);
    if(!catalogue(prefix,p,e)||!parameters(prefix,pub,p,refit,e,iterations)||
       !curves(prefix,"table4",pub)||!curves(prefix,"refit",refit)||!surface(prefix,refit))return EXIT_FAILURE;
    return EXIT_SUCCESS;
}
