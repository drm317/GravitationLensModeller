package lensing.physics;

import java.util.List;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertThrows;
import static java.lang.Math.*;
import static lensing.physics.PointSolver.*;
import static lensing.physics.PointSolver.Type.*;
import static lensing.physics.Vec2.ZERO;

public final class PhysicsTest {
    private static final Lens EMPTY = new Lens(0, 1, 0, 0);
    private static final Lens SIS = new Lens(1, 1, 0, 0);
    private static final Lens SIE = new Lens(1, .7, 0, 0);
    private static final Lens SHEAR = new Lens(1, .7, .08, .04);
    private static final Lens FLAT = new Lens(1, .2, -.15, .2);
    private static final double H = 1e-5;

    private static void check(boolean ok, String name) {
        if (!ok) throw new AssertionError(name);
    }

    private static void near(double actual, double expected, double tolerance) {
        check(Double.isFinite(actual) && abs(actual - expected) <= tolerance,
              actual + " differs from " + expected + " by more than " + tolerance);
    }

    private static void rejects(Runnable action) {
        assertThrows(IllegalArgumentException.class, action::run);
    }

    @Test
    void sampling() {
        var empty = new RayTracing(EMPTY, new Vec2(-1, 1), 1, 3, 3, 1);
        var ring = new RayTracing(SIS, ZERO, 1, 3, 3, 1);
        near(empty.pixel(0, 0), 1, 1e-14);
        near(ring.pixel(2, 1), 1, 1e-14);
        near(ring.pixel(1, 1), 0, 0);
        near(new RayTracing(EMPTY, ZERO, 1, 2, 1, 2).pixel(0, 0), exp(-.25), 1e-14);
        check(Double.isNaN(empty.pixel(3, 0)), "outside field");
        rejects(() -> new RayTracing(EMPTY, ZERO, 1, 2, 1, 0));
    }

    @Test
    void analyticLimits() {
        near(EMPTY.evaluate(ZERO).det(), 1, 0);
        near(EMPTY.evaluate(ZERO).mu(), 1, 0);
        near(new Lens(0, 1, .12, -.08).evaluate(new Vec2(.4, -.7)).det(), 1 - .12*.12 - .08*.08, 1e-14);
        var outer = SIS.evaluate(new Vec2(1.2, 0));
        var inner = SIS.evaluate(new Vec2(-.8, 0));
        near(outer.beta().x(), .2, 1e-14);
        near(inner.beta().x(), .2, 1e-14);
        near(outer.kappa(), 1 / 2.4, 1e-14);
        near(outer.mu(), 6, 1e-12);
        near(inner.mu(), -4, 1e-12);
        near(Fermat.at(SIS, ZERO, new Vec2(.2, 0)).total(), .02, 1e-14);
        rejects(() -> SIS.map(ZERO));
        rejects(() -> EMPTY.critical(0));
        rejects(() -> new Lens(1, 0, 0, 0));
        rejects(() -> new Lens(1, 1, .8, .8));
        rejects(() -> solve(SIS, ZERO, 0));
        near(SIE.critical(0).x(), 1 / sqrt(.7), 1e-14);
        near(SIE.critical(PI / 2).y(), sqrt(.7), 1e-14);
        near(SIE.map(SIE.critical(0)).y(), 0, 1e-14);
        near(SIE.map(SIE.critical(PI / 2)).x(), 0, 1e-14);
    }

    @Test
    void jacobians() {
        for (Lens l : List.of(SIS, SHEAR, FLAT, new Lens(1, .9999999, .03, .1), new Lens(1, .01, .07, -.12))) {
            for (int i = 0; i < 32; i++) {
                double phi = .07 + i * TAU / 32;
                Vec2 t = Vec2.direction(phi).scale(.25 + i * .09);
                var e = l.evaluate(t);
                // Independent central differences of both columns of the ray map.
                Vec2 x = new Vec2(H, 0), y = new Vec2(0, H);
                Vec2 dx = l.map(t.plus(x)).minus(l.map(t.minus(x))).scale(.5 / H);
                Vec2 dy = l.map(t.plus(y)).minus(l.map(t.minus(y))).scale(.5 / H);
                near(dx.x(), e.a11(), 2e-6);
                near(dx.y(), e.a12(), 2e-6);
                near(dy.x(), e.a12(), 2e-6);
                near(dy.y(), e.a22(), 2e-6);
                near(e.det(), e.a11() * e.a22() - e.a12() * e.a12(), 1e-10);
                near(e.det(), pow(1 - e.kappa(), 2) - pow(e.shear1(), 2) - pow(e.shear2(), 2), 1e-10);
                Vec2 critical = l.critical(phi);
                near(l.evaluate(critical).det(), 0, 1e-12);
                near(l.evaluate(critical).beta().minus(l.map(critical)).norm(), 0, 1e-14);
                check(l.evaluate(critical.scale(1.01)).det() > 0, "outer parity");
                check(l.evaluate(critical.scale(.99)).det() < 0, "inner parity");
                if (l == SIS) {
                    near(critical.norm(), 1, 1e-14);
                    near(l.map(critical).norm(), 0, 1e-14);
                    near(l.pseudocaustic(phi).norm(), 1, 1e-14);
                }
            }
        }
    }

    private static Solution verified(Lens lens, Vec2 source, int steps) {
        Solution s = solve(lens, source, steps);
        double previous = 0;
        for (Image p : s.images()) {
            near(lens.map(p.theta()).minus(source).norm(), 0, 1e-9);
            check(s.relative(p) >= previous, "arrival order");
            previous = s.relative(p);
            if (p.type() != CRITICAL) near(p.mu() * p.evaluation().det(), 1, 1e-12);
        }
        if (!s.images().isEmpty()) near(s.relative(s.images().getFirst()), 0, 0);
        return s;
    }

    private static Solution expect(Lens lens, Vec2 source, int count, Status status) {
        Solution s = verified(lens, source, 4096);
        check(s.images().size() == count && s.status() == status, "unexpected solution " + s);
        return s;
    }

    private static void contains(Solution s, Vec2 theta) {
        check(s.images().stream().anyMatch(p -> p.theta().minus(theta).norm() <= 1e-7), "missing " + theta);
    }

    @Test
    void multiplicity() {
        var pair = expect(SIS, new Vec2(.2, 0), 2, Status.OK);
        var outer = pair.images().getFirst();
        var inner = pair.images().getLast();
        near(outer.theta().x(), 1.2, 1e-14);
        near(inner.theta().x(), -.8, 1e-14);
        near(outer.mu(), 6, 1e-12);
        near(inner.mu(), -4, 1e-12);
        near(outer.fermat().total(), -.7, 1e-14);
        near(inner.fermat().total(), -.3, 1e-14);
        near(pair.relative(inner), .4, 1e-14);
        near(Fermat.delayDays(.4, 1000), 11.200201, 1e-6);
        check(Double.isNaN(Fermat.delayDays(1, 0)), "invalid distance");
        check(outer.type() == MINIMUM && inner.type() == SADDLE, "SIS types");
        expect(SIS, new Vec2(.12, .16), 2, Status.OK);
        near(expect(SIS, new Vec2(2, 0), 1, Status.OK).images().getFirst().theta().x(), 3, 1e-14);
        check((expect(SIS, new Vec2(1, 0), 1, Status.OK).warnings() & NEAR_SINGULAR) != 0, "pseudocaustic");
        near(expect(SIS, ZERO, 0, Status.EINSTEIN_RING).ringRadius(), 1, 0);
        var shear = expect(new Lens(0, .7, .2, .1), new Vec2(.3, -.1), 1, Status.OK);
        near(shear.images().getFirst().mu(), 1 / .95, 1e-14);
        var origin = expect(EMPTY, ZERO, 1, Status.OK).images().getFirst();
        check(origin.type() == MINIMUM, "empty minimum");
        near(origin.fermat().total(), 0, 0);
        var quad = expect(SIE, new Vec2(.04, .03), 4, Status.OK);
        check(quad.images().stream().map(Image::type).toList().equals(List.of(MINIMUM, MINIMUM, SADDLE, SADDLE)),
              "quad types");
        expect(SIE, new Vec2(2, 0), 1, Status.OK);
        expect(SIE, new Vec2(.5, 0), 2, Status.OK);
        expect(SIE, ZERO, 4, Status.OK);
        for (double phi : new double[]{0, .4}) {
            Vec2 t = SIE.critical(phi);
            var s = expect(SIE, SIE.map(t), phi == 0 ? 2 : 3, Status.UNRESOLVED);
            contains(s, t);
            check((s.warnings() & NEAR_CAUSTIC) != 0, "merged roots");
        }
        double cusp = SIE.map(SIE.critical(0)).x();
        expect(SIE, new Vec2(cusp - 1e-8, 0), 4, Status.OK);
        expect(SIE, new Vec2(cusp + 1e-8, 0), 2, Status.OK);
    }

    @Test
    void inversion() {
        for (Lens l : List.of(SHEAR, FLAT, new Lens(1, .01, .1, .2), new Lens(1, .99, .6, -.1),
                              new Lens(.2, .95, .1, .01), new Lens(2, 1, .02, -.2))) {
            for (int i = 0; i < 24; i++) {
                Vec2 t = Vec2.direction(.13 + i * TAU / 24).scale(.23 + .13 * i);
                Vec2 b = new Vec2(.03, -.05), mapped = l.map(t);
                near(Fermat.at(l, t, b).mass(), t.dot(l.deflect(t)), 1e-14);
                // The Fermat gradient must equal the residual of the lens equation.
                for (Vec2 axis : List.of(new Vec2(1, 0), new Vec2(0, 1))) {
                    double plus = Fermat.at(l, t.plus(axis.scale(H)), b).total();
                    double minus = Fermat.at(l, t.minus(axis.scale(H)), b).total();
                    near((plus - minus) / (2 * H), mapped.minus(b).dot(axis), 1e-7);
                }
                var coarse = verified(l, mapped, 512);
                var fine = verified(l, mapped, 4096);
                contains(coarse, t);
                check(coarse.images().size() == fine.images().size(), "refined count");
                fine.images().forEach(p -> contains(coarse, p.theta()));
            }
        }
    }
}
