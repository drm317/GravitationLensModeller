package lensing.physics;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;

import static java.lang.Math.*;

public final class PointSolver {
    private PointSolver() {}

    public enum Status { OK, EINSTEIN_RING, UNRESOLVED }
    public enum Type { MINIMUM, SADDLE, MAXIMUM, CRITICAL }
    public static final int NEAR_CAUSTIC = 1, NEAR_SINGULAR = 2;

    public record Image(Vec2 theta, double residual, Lens.Evaluation evaluation, Fermat fermat) {
        public Type type() {
            // Hessian determinant and trace classify stationary points of the arrival surface.
            if (abs(evaluation.det()) <= 1e-10) return Type.CRITICAL;
            if (evaluation.det() < 0) return Type.SADDLE;
            return evaluation.a11() + evaluation.a22() > 0 ? Type.MINIMUM : Type.MAXIMUM;
        }

        public double mu() { return type() == Type.CRITICAL ? Double.POSITIVE_INFINITY : evaluation.mu(); }
        public int parity() { return type() == Type.CRITICAL ? 0 : evaluation.parity(); }
        public String label() { return type().name().toLowerCase(Locale.ROOT); }
    }

    public record Solution(List<Image> images, Status status, int warnings, double ringRadius) {
        public Solution { images = List.copyOf(images); }
        public String label() { return status.name().toLowerCase(Locale.ROOT); }
        public double relative(Image image) {
            return image.fermat.total() - images.getFirst().fermat.total();
        }
    }

    private static final Comparator<Image> ARRIVAL = Comparator
            .comparingDouble((Image p) -> p.fermat.total())
            .thenComparingDouble(p -> p.theta.x()).thenComparingDouble(p -> p.theta.y());

    public static Solution solve(Lens lens, Vec2 source, int steps) {
        if (steps < 64 || steps > 1_000_000) throw new IllegalArgumentException("Invalid solver steps");
        double distance = source.norm();
        double scale = max(lens.b(), distance);
        double size = scale > 0 ? scale : 1;
        double tolerance = 64 * ulp(1.0) * size;
        var candidates = new ArrayList<Vec2>();
        int warnings = 0;

        if (lens.b() == 0) {
            // Pure shear has a single image from the inverse linear mapping.
            double x = source.x(), y = source.y(), det = lens.linearDet();
            candidates.add(new Vec2(((1 + lens.gamma1()) * x + lens.gamma2() * y) / det,
                    (lens.gamma2() * x + (1 - lens.gamma1()) * y) / det));
        } else if (lens.q() == 1 && lens.gamma1() == 0 && lens.gamma2() == 0) {
            // Exact SIS solutions avoid the angular degeneracy of an Einstein ring.
            if (distance == 0) return new Solution(List.of(), Status.EINSTEIN_RING, 0, lens.b());
            Vec2 n = source.scale(1 / distance);
            candidates.add(n.scale(lens.b() + distance));
            if (lens.b() - distance > tolerance) candidates.add(n.scale(distance - lens.b()));
            else if (abs(distance - lens.b()) <= tolerance) warnings |= NEAR_SINGULAR;
        } else {
            var search = new AngularSearch(lens, source, steps, tolerance);
            if (search.degenerate()) return new Solution(List.of(), Status.UNRESOLVED, NEAR_CAUSTIC, 0);
            for (double phi : search.roots()) {
                // Project onto M n to recover the radius. Negative radii belong to the opposite ray.
                Vec2 n = Vec2.direction(phi), m = lens.linear(n);
                double radius = m.dot(source.plus(lens.deflect(n))) / m.squared();
                if (!Double.isFinite(radius)) throw new ArithmeticException("Invalid image radius");
                if (abs(radius) <= tolerance) warnings |= NEAR_SINGULAR;
                else if (radius > 0) candidates.add(n.scale(radius));
            }
            if (search.nearCaustic(size)) warnings |= NEAR_CAUSTIC;
        }
        return catalogue(lens, source, candidates, size, warnings);
    }

    private static Solution catalogue(Lens lens, Vec2 source, List<Vec2> candidates, double size, int warnings) {
        var images = new ArrayList<Image>();
        Status status = Status.OK;
        for (Vec2 theta : candidates) {
            // Verify the full two-dimensional lens equation and merge roundoff duplicates.
            var evaluation = lens.evaluate(theta);
            double residual = evaluation.beta().minus(source).norm();
            if (!Double.isFinite(residual) || residual > 2e-10 * size) {
                status = Status.UNRESOLVED;
                continue;
            }
            double tolerance = 128 * ulp(1.0) * max(size, theta.norm());
            if (images.stream().anyMatch(p -> theta.minus(p.theta).norm() <= tolerance)) continue;
            if (images.size() == 32) throw new ArithmeticException("Too many images");
            var image = new Image(theta, residual, evaluation, Fermat.at(lens, theta, source));
            if (image.type() == Type.CRITICAL) status = Status.UNRESOLVED;
            if (abs(evaluation.det()) < 1e-4) warnings |= NEAR_CAUSTIC;
            images.add(image);
        }
        if (images.isEmpty()) status = Status.UNRESOLVED;
        return new Solution(images.stream().sorted(ARRIVAL).toList(), status, warnings, 0);
    }
}
