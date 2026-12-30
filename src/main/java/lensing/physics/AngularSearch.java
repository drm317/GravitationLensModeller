package lensing.physics;

import java.util.ArrayList;
import java.util.List;
import java.util.function.DoubleUnaryOperator;
import java.util.function.IntToDoubleFunction;
import java.util.stream.IntStream;

import static java.lang.Math.*;

/** Eliminate the radius by requiring M n and β + α(n) to be parallel. */
record AngularSearch(Lens lens, Vec2 source, int steps, double tolerance) {
    private double angular(double phi, int order) {
        Vec2 n = Vec2.direction(phi);
        Vec2 m = lens.linear(n);
        Vec2 v = source.plus(lens.deflect(n));
        double f = m.cross(v);
        if (order == 0) return f;

        // Differentiate F using n' = t and α' = k t along the unit circle.
        Vec2 t = new Vec2(-n.y(), n.x());
        Vec2 mt = lens.linear(t);
        double q = lens.q(), r = hypot(q * n.x(), n.y());
        double k = lens.b() * sqrt(q) / r;
        if (order == 1) return mt.cross(v) + k * m.cross(t);
        double kp = -k * (1 - q * q) * n.x() * n.y() / (r * r);
        return -f + 2 * k * mt.cross(t) + kp * m.cross(t) - k * m.cross(n);
    }

    boolean degenerate() {
        return IntStream.range(0, 32).allMatch(i -> abs(angular(TAU * i / 32, 0)) <= 8 * tolerance);
    }

    List<Double> roots() {
        // F'' splits F' into monotone intervals. Its roots in turn separate close fold/cusp images.
        var inflections = crossings(phi -> angular(phi, 2), i -> TAU * i / steps, steps, 0, true);
        var extrema = crossings(phi -> angular(phi, 1), inflections::get,
                                inflections.size() - 1, tolerance, true);
        return crossings(phi -> angular(phi, 0), extrema::get,
                         extrema.size() - 1, tolerance, false);
    }

    private static List<Double> crossings(DoubleUnaryOperator f, IntToDoubleFunction bound,
                                          int intervals, double tol, boolean partition) {
        var roots = new ArrayList<Double>();
        double a = 0, fa = f.applyAsDouble(a);
        if (partition || abs(fa) <= tol) roots.add(a);
        for (int i = 1; i <= intervals; i++) {
            double b = bound.applyAsDouble(i), fb = f.applyAsDouble(b);
            if (!Double.isFinite(fb)) throw new ArithmeticException("Invalid angular condition");
            if (abs(fa) > tol && abs(fb) > tol && signum(fa) != signum(fb))
                append(roots, bisect(f, a, b, fa));
            // A tangent root can touch zero at a stationary boundary without changing sign.
            if (abs(fb) <= tol) append(roots, b);
            a = b;
            fa = fb;
        }
        if (partition) append(roots, TAU);
        else if (roots.size() > 1 && roots.getFirst() < 1e-14 && TAU - roots.getLast() < 1e-14)
            roots.removeLast(); // 0 and 2π identify the same ray.
        return roots;
    }

    private static void append(List<Double> roots, double angle) {
        if (roots.isEmpty() || angle - roots.getLast() >= 8 * ulp(1.0)) roots.add(angle);
    }

    private static double bisect(DoubleUnaryOperator f, double a, double b, double fa) {
        for (int i = 0; i < 70; i++) {
            double mid = a + (b - a) / 2;
            if (mid == a || mid == b) return mid;
            double value = f.applyAsDouble(mid);
            if (value == 0) return mid;
            if (signum(value) == signum(fa)) a = mid;
            else b = mid;
        }
        return a + (b - a) / 2;
    }

    boolean nearCaustic(double size) {
        // Approximate the caustic by chords and project the source onto each segment.
        double threshold = size * max(1e-7, 8 * TAU * TAU / ((double) steps * steps));
        Vec2 start = lens.map(lens.critical(0));
        for (int i = 1; i <= steps; i++) {
            Vec2 end = lens.map(lens.critical(TAU * i / steps));
            Vec2 chord = end.minus(start), offset = source.minus(start);
            double u = chord.squared() == 0 ? 0 : clamp(offset.dot(chord) / chord.squared(), 0, 1);
            if (offset.minus(chord.scale(u)).norm() < threshold) return true;
            start = end;
        }
        return false;
    }
}
