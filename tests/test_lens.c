#include "lens.h"
#include "ray_tracing.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int checks=0,failures=0;
static void near(const char *label,double actual,double expected,double atol) {
    checks++;
    if (!isfinite(actual)||fabs(actual-expected)>atol) {
        fprintf(stderr,"FAIL %s: %.16g expected %.16g (tol %.2g)\n",label,actual,expected,atol);
        failures++;
    }
}
static void check(const char *label,bool condition) {
    checks++;
    if (!condition) { fprintf(stderr,"FAIL %s\n",label);failures++; }
}
static LensEvaluation evaluate(Lens l, Vec2 t) {
    LensEvaluation e={0};
    check("evaluate",lens_evaluate(l,t,&e));
    return e;
}
static Vec2 map(Lens l,Vec2 t) {
    Vec2 b={0,0};check("map",lens_map(l,t,&b));return b;
}

static void test_ray_tracing(void) {
    const Lens empty = {0, 1, 0, 0}, sis = {1, 1, 0, 0};
    const GaussianSource centred = {{0, 0}, 1}, offset = {{-1, 1}, 1};
    const ImageField field = {3, 3, 1};
    near("upper left peak", lens_gaussian_pixel(empty, offset, field, 0, 0), 1, 1e-14);
    near("Einstein radius", lens_gaussian_pixel(sis, centred, field, 2, 1), 1, 1e-14);
    near("singular sample", lens_gaussian_pixel(sis, centred, field, 1, 1), 0, 0);
    /* Two samples per axis at offsets +/-0.5 from the pixel centre. */
    near("Gaussian subpixel mean", lens_gaussian_pixel(empty, centred, (ImageField){2, 1, 2}, 0, 0),
         exp(-0.25), 1e-14);
    check("outside field", isnan(lens_gaussian_pixel(empty, centred, field, 3, 0)));
    check("zero samples", isnan(lens_gaussian_pixel(empty, centred, (ImageField){2, 1, 0}, 0, 0)));
}

int main(void) {
    test_ray_tracing();
    const Lens sis={1,1,0,0}, sie={1,.7,.08,.04}, empty={0,1,0,0};
    LensEvaluation e=evaluate(empty,(Vec2){0,0});
    near("empty det",e.det,1,1e-14); near("empty mu",e.mu,1,1e-14);
    e=evaluate((Lens){0,1,.12,-.08},(Vec2){.4,-.7});
    near("pure shear determinant",e.det,1-.12*.12-.08*.08,1e-14);
    e=evaluate(sis,(Vec2){1.2,0});
    near("SIS outer source x",e.beta.x,.2,1e-14);
    near("SIS outer signed mu",e.mu,6,1e-12);
    near("SIS outer convergence",e.kappa,1./2.4,1e-14);
    e=evaluate(sis,(Vec2){-.8,0});
    near("SIS inner source x",e.beta.x,.2,1e-14);
    near("SIS inner signed mu",e.mu,-4,1e-12);
    Vec2 t,b;
    check("singularity undefined",!lens_map(sis,(Vec2){0,0},&b));
    check("zero mass has no critical curve",!lens_critical(empty,0,&t,&b));
    check("invalid q",!lens_valid((Lens){1,0,0,0}));
    check("invalid shear",!lens_valid((Lens){1,1,.8,.8}));

    const Lens models[]={sis,sie,{1,.2,-.15,.2},{1,.9999999,.03,.1},{1,.01,.07,-.12}};
    for(size_t model=0;model<sizeof models/sizeof *models;model++) {
        const Lens l=models[model];
        for(int i=0;i<32;i++) {
            double phi=.07+i*2*acos(-1.0)/32;
            double r=.25+i*.09, h=1e-5;
            t=(Vec2){r*cos(phi),r*sin(phi)};
            e=evaluate(l,t);
            Vec2 xp=map(l,(Vec2){t.x+h,t.y}),xm=map(l,(Vec2){t.x-h,t.y});
            Vec2 yp=map(l,(Vec2){t.x,t.y+h}),ym=map(l,(Vec2){t.x,t.y-h});
            near("finite difference A11",e.A.a11,(xp.x-xm.x)/(2*h),2e-6);
            near("finite difference A21",e.A.a21,(xp.y-xm.y)/(2*h),2e-6);
            near("finite difference A12",e.A.a12,(yp.x-ym.x)/(2*h),2e-6);
            near("finite difference A22",e.A.a22,(yp.y-ym.y)/(2*h),2e-6);
            near("Jacobian symmetric",e.A.a12,e.A.a21,1e-14);
            near("det by matrix",e.det,e.A.a11*e.A.a22-e.A.a12*e.A.a21,1e-10);
            near("det by kappa/shear",e.det,(1-e.kappa)*(1-e.kappa)-e.shear1*e.shear1-e.shear2*e.shear2,1e-10);
            check("critical sample",lens_critical(l,phi,&t,&b));
            e=evaluate(l,t);
            near("critical determinant",e.det,0,1e-12);
            near("mapped caustic x",e.beta.x,b.x,1e-14);
            near("mapped caustic y",e.beta.y,b.y,1e-14);
            check("outside critical positive",evaluate(l,(Vec2){1.01*t.x,1.01*t.y}).det>0);
            check("inside critical negative",evaluate(l,(Vec2){.99*t.x,.99*t.y}).det<0);
            if(model==0) {
                near("SIS critical radius",hypot(t.x,t.y),1,1e-14);
                near("SIS point caustic",hypot(b.x,b.y),0,1e-14);
                check("SIS pseudo valid",lens_pseudocaustic(l,phi,&b));
                near("SIS pseudo radius",hypot(b.x,b.y),1,1e-14);
            }
        }
    }
    /* Principal-axis cusp positions of the unsheared q=.7 SIE. */
    const Lens ell={1,.7,0,0};
    check("x-axis critical",lens_critical(ell,0,&t,&b));
    near("x-axis critical radius",t.x,1/sqrt(.7),1e-14);
    near("x-axis cusp y",b.y,0,1e-14);
    check("y-axis critical",lens_critical(ell,acos(-1.0)/2,&t,&b));
    near("y-axis critical radius",t.y,sqrt(.7),1e-14);
    near("y-axis cusp x",b.x,0,1e-14);
    printf("%d numerical assertions, %d failures\n",checks,failures);
    return failures?EXIT_FAILURE:EXIT_SUCCESS;
}
