package lensing.physics;

/** Arrival potential components in square arcseconds. */
public record Fermat(double geometric, double mass, double shear) {
    public static Fermat at(Lens lens, Vec2 theta, Vec2 source) {
        // Euler's identity for the degree-one mass potential gives ψ = θ·α.
        // Its central limit is zero even though the deflection there is undefined.
        double mass = theta.isZero() ? 0 : theta.dot(lens.deflect(theta));
        double x = theta.x(), y = theta.y();
        double shear = .5 * lens.gamma1() * (x * x - y * y) + lens.gamma2() * x * y;
        Fermat result = new Fermat(.5 * theta.minus(source).squared(), mass, shear);
        if (!Double.isFinite(result.total())) throw new ArithmeticException("Fermat overflow");
        return result;
    }

    public double total() { return geometric - mass - shear; }

    public static double delayDays(double delta, double distanceMpc) {
        if (!Double.isFinite(delta) || !Double.isFinite(distanceMpc) || distanceMpc <= 0)
            return Double.NaN;
        // Δt = DΔt Δφ / c. Convert both angular factors to radians and Mpc/c to days.
        double radians = Math.PI / (180 * 3600);
        double daysPerMpc = 3.0856775814913673e22 / 299792458 / 86400;
        return delta * distanceMpc * daysPerMpc * radians * radians;
    }
}
