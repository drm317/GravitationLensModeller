package lensing.physics;

import static java.lang.Math.*;

/** Singular isothermal ellipsoid with external shear. Angular coordinates are in arcseconds. */
public record Lens(double b, double q, double gamma1, double gamma2) {
    public Lens {
        if (!(b >= 0 && Double.isFinite(b) && q >= .01 && q <= 1 && hypot(gamma1, gamma2) < 1))
            throw new IllegalArgumentException("Require finite b >= 0, .01 <= q <= 1 and |gamma| < 1");
    }

    public boolean singularAt(Vec2 theta) { return b > 0 && theta.isZero(); }

    public Vec2 deflect(Vec2 theta) {
        if (b == 0) return Vec2.ZERO;
        if (theta.isZero()) throw new IllegalArgumentException("Undefined central deflection");

        // Scale-free SIE deflection depends only on the ray direction. Take the SIS limit explicitly.
        double radius = theta.norm();
        double c = theta.x() / radius, s = theta.y() / radius;
        double e = sqrt((1 - q) * (1 + q));
        if (e == 0) return new Vec2(b * c, b * s);
        double r = hypot(q * c, s);
        double k = b * sqrt(q) / e;
        double z = e * s / r;
        // log1p retains precision in atanh(z) near the circular limit.
        return new Vec2(k * atan(e * c / r), k * .5 * (log1p(z) - log1p(-z)));
    }

    Vec2 linear(Vec2 t) {
        return new Vec2((1 - gamma1) * t.x() - gamma2 * t.y(),
                        (1 + gamma1) * t.y() - gamma2 * t.x());
    }

    double linearDet() { return 1 - gamma1 * gamma1 - gamma2 * gamma2; }

    /** Lens equation β = (I − Γ)θ − α(θ). */
    public Vec2 map(Vec2 theta) { return linear(theta).minus(deflect(theta)); }

    public record Evaluation(Vec2 beta, double a11, double a12, double a22, double det,
                             double kappa, double shear1, double shear2) {
        public double mu() { return det == 0 ? Double.POSITIVE_INFINITY : 1 / det; }
        public int parity() { return (int) signum(det); }
    }

    public Evaluation evaluate(Vec2 theta) {
        Vec2 beta = map(theta);
        double h11 = 0, h12 = 0, h22 = 0;
        if (b > 0) {
            // The potential Hessian is K times the projector onto the tangent of the ray.
            double radius = theta.norm();
            double c = theta.x() / radius, s = theta.y() / radius;
            double k = (b / radius) * sqrt(q) / hypot(q * c, s);
            h11 = k * s * s;
            h12 = -k * c * s;
            h22 = k * c * c;
        }
        // Rank-one determinant update avoids subtracting nearly equal terms of order K².
        double det = linearDet() - (1 + gamma1) * h11 - (1 - gamma1) * h22 - 2 * gamma2 * h12;
        double kappa = (h11 + h22) / 2;
        if (!Double.isFinite(det) || !Double.isFinite(kappa))
            throw new ArithmeticException("Jacobian overflow");
        return new Evaluation(beta, 1 - gamma1 - h11, -gamma2 - h12, 1 + gamma1 - h22,
                              det, kappa, gamma1 + (h11 - h22) / 2, gamma2 + h12);
    }

    public Vec2 critical(double phi) {
        if (b == 0) throw new IllegalArgumentException("No critical curve for zero mass");
        // Solve det A = 0 analytically for the radius along this direction.
        double c = cos(phi), s = sin(phi);
        double radius = b * sqrt(q) / hypot(q * c, s)
                * (1 - gamma1 * (c * c - s * s) - 2 * gamma2 * c * s) / linearDet();
        return new Vec2(radius * c, radius * s);
    }

    public Vec2 pseudocaustic(double phi) {
        if (b == 0) throw new IllegalArgumentException("No pseudocaustic for zero mass");
        // In the directional limit θ → 0 the linear contribution vanishes.
        return deflect(Vec2.direction(phi)).scale(-1);
    }
}
