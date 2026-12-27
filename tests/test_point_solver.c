#include "point_solver.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int checks,failures;
static void check(const char *name,int condition){
    checks++;if(!condition){fprintf(stderr,"FAIL %s\n",name);failures++;}
}
static void near(const char *name,double a,double b,double tol){
    checks++;if(!isfinite(a)||fabs(a-b)>tol){
        fprintf(stderr,"FAIL %s: %.17g != %.17g (tol %.2g)\n",name,a,b,tol);failures++;
    }
}
static ImageSolution solve(Lens l,Vec2 beta,int steps){
    ImageSolution result;
    check("solve",lens_solve_images(l,beta,steps,&result));
    for(size_t i=0;i<result.count;i++){
        const PointImage *p=&result.images[i];
        Vec2 b;
        check("map returned image",lens_map(l,p->theta,&b));
        near("image source x",b.x,beta.x,1e-9);
        near("image source y",b.y,beta.y,1e-9);
        check("sorted delays",p->relative_fermat>=0);
        if(i)check("time order",p->relative_fermat>=result.images[i-1].relative_fermat);
        else near("first relative delay",p->relative_fermat,0,0);
        if(p->type!=IMAGE_CRITICAL)near("magnification determinant",p->mu*p->det,1,1e-12);
    }
    return result;
}
static int contains(ImageSolution s,Vec2 t,double tol){
    for(size_t i=0;i<s.count;i++)
        if(hypot(s.images[i].theta.x-t.x,s.images[i].theta.y-t.y)<=tol)return 1;
    return 0;
}

int main(void){
    const Lens sis={1,1,0,0},sie={1,.7,0,0};
    ImageSolution s=solve(sis,(Vec2){.2,0},4096);
    check("SIS double",s.count==2&&s.status==SOLVE_OK);
    near("outer theta",s.images[0].theta.x,1.2,1e-14);
    near("inner theta",s.images[1].theta.x,-.8,1e-14);
    near("outer mu",s.images[0].mu,6,1e-12);
    near("inner mu",s.images[1].mu,-4,1e-12);
    near("SIS Fermat outer",s.images[0].fermat.total,-.7,1e-14);
    near("SIS Fermat inner",s.images[1].fermat.total,-.3,1e-14);
    near("SIS Fermat difference",s.images[1].relative_fermat,.4,1e-14);
    near("SIS delay 1000 Mpc (days)",lens_delay_days(.4,1000),11.200201,1e-6);
    check("minimum then saddle",s.images[0].type==IMAGE_MINIMUM&&s.images[1].type==IMAGE_SADDLE);
    check("invalid distance",isnan(lens_delay_days(1,0)));
    check("rotation SIS double",solve(sis,(Vec2){.12,.16},4096).count==2);
    s=solve(sis,(Vec2){2,0},4096);
    check("SIS single",s.count==1&&s.status==SOLVE_OK);
    near("SIS single theta",s.images[0].theta.x,3,1e-14);
    s=solve(sis,(Vec2){1,0},4096);
    check("SIS pseudocaustic",s.count==1&&(s.warnings&SOLVER_NEAR_SINGULAR));
    s=solve(sis,(Vec2){0,0},4096);
    check("Einstein ring distinct",s.count==0&&s.status==SOLVE_RING);
    near("ring radius",s.ring_radius,1,0);
    s=solve((Lens){0,.7,.2,.1},(Vec2){.3,-.1},4096);
    check("pure shear one image",s.count==1&&s.status==SOLVE_OK);
    near("pure shear signed mu",s.images[0].mu,1/.95,1e-14);
    s=solve((Lens){0,1,0,0},(Vec2){0,0},4096);
    check("zero mass origin",s.count==1&&s.images[0].type==IMAGE_MINIMUM);
    near("zero mass Fermat",s.images[0].fermat.total,0,0);
    s=solve(sie,(Vec2){.04,.03},4096);
    check("default four images",s.count==4&&s.status==SOLVE_OK);
    check("default two minima/two saddles",s.images[0].type==IMAGE_MINIMUM&&s.images[1].type==IMAGE_MINIMUM&&
          s.images[2].type==IMAGE_SADDLE&&s.images[3].type==IMAGE_SADDLE);
    s=solve(sie,(Vec2){2,0},4096);
    check("SIE outside pseudocaustic",s.count==1);
    s=solve(sie,(Vec2){.5,0},4096);
    check("SIE double",s.count==2);
    s=solve(sie,(Vec2){0,0},4096);
    check("SIE centred four",s.count==4);
    /* Fold and cusp from independently computed critical curve. */
    for(int k=0;k<2;k++){
        Vec2 t,b;
        check("critical sample",lens_critical(sie,k?.4:0,&t,&b));
        s=solve(sie,b,4096);
        check("critical root found",contains(s,t,1e-7));
        check("critical warning",s.status==SOLVE_UNRESOLVED&&(s.warnings&SOLVER_NEAR_CAUSTIC));
        check("merged critical roots",s.count==(size_t)(k?3:2));
    }
    /* Move across the cusp along its symmetry axis. Within the caustic, even
     * a near-coincident triplet must be distinguished at finite precision. */
    Vec2 ct,cb;
    lens_critical(sie,0,&ct,&cb);
    s=solve(sie,(Vec2){cb.x-1e-8,0},4096);
    check("near cusp inner quadruple",s.count==4);
    s=solve(sie,(Vec2){cb.x+1e-8,0},4096);
    check("near cusp outer double",s.count==2);

    const Lens models[]={{1,.7,.08,.04},{1,.2,-.15,.2},{1,.01,.1,.2},{1,.99,.6,-.1},{.2,.95,.1,.01},{2,1,.02,-.2}};
    for(size_t k=0;k<sizeof models/sizeof *models;k++){
        Lens l=models[k];
        for(int i=0;i<24;i++){
            const double phi=.13+i*2*acos(-1.)/24,r=.23+.13*i;
            const Vec2 t={r*cos(phi),r*sin(phi)};
            const Vec2 b={.03,-.05};
            FermatPotential p,xp,xm,yp,ym;
            Vec2 alpha,bmap;
            double h=1e-5;
            check("potential",lens_fermat(l,t,b,&p));
            check("gradient map",lens_map(l,t,&bmap));
            check("deflection",lens_deflect(l,t,&alpha));
            near("homogeneous potential",p.mass,t.x*alpha.x+t.y*alpha.y,1e-14);
            check("potential xp",lens_fermat(l,(Vec2){t.x+h,t.y},b,&xp));
            check("potential xm",lens_fermat(l,(Vec2){t.x-h,t.y},b,&xm));
            check("potential yp",lens_fermat(l,(Vec2){t.x,t.y+h},b,&yp));
            check("potential ym",lens_fermat(l,(Vec2){t.x,t.y-h},b,&ym));
            near("Fermat gradient x",(xp.total-xm.total)/(2*h),bmap.x-b.x,1e-7);
            near("Fermat gradient y",(yp.total-ym.total)/(2*h),bmap.y-b.y,1e-7);
            /* Generate a known image, then invert the resulting source
             * position; compare a coarse and high-resolution solve. */
            s=solve(l,bmap,512);
            check("known image recovered",contains(s,t,1e-7));
            ImageSolution z=solve(l,bmap,4096);
            check("refined count agrees",z.count==s.count);
            for(size_t j=0;j<z.count;j++)check("refined images agree",contains(s,z.images[j].theta,1e-7));
        }
    }
    FermatPotential p;
    check("origin continuous potential",lens_fermat(sis,(Vec2){0,0},(Vec2){.2,0},&p));
    near("origin geometric",p.total,.02,1e-14);
    check("invalid solver steps",!lens_solve_images(sis,(Vec2){0,0},0,&s));
    printf("%d point-solver / Fermat assertions, %d failures\n",checks,failures);
    return failures?EXIT_FAILURE:EXIT_SUCCESS;
}
