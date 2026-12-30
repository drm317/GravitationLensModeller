package lensing.b1555;

import lensing.physics.Fermat;
import lensing.physics.Lens;
import lensing.physics.PointSolver;
import lensing.physics.Vec2;

import java.util.*;
import java.util.stream.*;

import static java.lang.Math.*;

/** Marlow et al. (1999), DOI 10.1086/300987. Positions are East/North offsets from A. */
record B1555Model(double b, double q, double pa, Vec2 centre, Vec2 source) {
    record Datum(Vec2 observed, double flux, Vec2 paper, double mu, double delay) {}

    // Table 2 MERLIN positions (arcsec) and fluxes (mJy), then Table 5 comparison values.
    static final List<Datum> DATA = List.of(
            new Datum(Vec2.ZERO, 17, new Vec2(.0039, .0056), 8.20, .48),
            new Datum(new Vec2(-.0726, .0480), 9.7, new Vec2(-.0753, .0436), -7.64, .49),
            new Datum(new Vec2(-.4117, -.0280), 8.3, new Vec2(-.4127, -.0322), 2.78, 0),
            new Datum(new Vec2(-.1619, -.3680), 1.3, new Vec2(-.1604, -.3664), -.50, 2.73));

    static B1555Model table4() {
        return new B1555Model(Cosmology.HISTORICAL.angularB(133.394), .4543, 1.9689,
                              new Vec2(-.1651, -.2403), new Vec2(-.1801, -.1532));
    }

    Lens lens() { return new Lens(b, q, 0, 0); }

    // Position angle is east of north. The local x axis follows the projected major axis.
    Vec2 toLensFrame(Vec2 sky) {
        double s = sin(toRadians(pa)), c = cos(toRadians(pa));
        Vec2 p = sky.minus(centre);
        return new Vec2(s * p.x() + c * p.y(), -c * p.x() + s * p.y());
    }

    Vec2 toSkyFrame(Vec2 p) {
        double s = sin(toRadians(pa)), c = cos(toRadians(pa));
        return centre.plus(new Vec2(s * p.x() - c * p.y(), c * p.x() + s * p.y()));
    }

    record Prediction(Vec2 sky, double mu, double relative) {
        double delay(Cosmology cosmology) { return Fermat.delayDays(relative, cosmology.timeDelayDistance()); }
    }

    record Evaluation(B1555Model model, List<Prediction> images, List<Double> residuals) {
        double ratio(int i) { return abs(images.get(i).mu / images.getFirst().mu); }
        private double chi(int from, int to) {
            return residuals.subList(from, to).stream().mapToDouble(r -> r * r).sum();
        }
        double positionChi() { return chi(0, 8); }
        double fluxChi() { return chi(8, 11); }
        double cost() { return positionChi() + fluxChi(); }
    }

    // Enumerate all 4! assignments once, then minimise squared sky separation for each model.
    private static Stream<List<Integer>> permutations(List<Integer> used) {
        if (used.size() == DATA.size()) return Stream.of(used);
        return IntStream.range(0, DATA.size()).boxed().filter(i -> !used.contains(i))
                .flatMap(i -> permutations(Stream.concat(used.stream(), Stream.of(i)).toList()));
    }

    private static final List<List<Integer>> ASSIGNMENTS = permutations(List.of()).toList();

    private static double separation(List<Prediction> images, List<Integer> order) {
        return IntStream.range(0, DATA.size()).mapToDouble(i ->
                images.get(order.get(i)).sky.minus(DATA.get(i).observed).squared()).sum();
    }

    Optional<Evaluation> evaluate() {
        if (!(b >= .05 && b <= 1 && q >= .01 && q <= 1 && Double.isFinite(pa))) return Optional.empty();
        var solution = PointSolver.solve(lens(), toLensFrame(source), 1024);
        if (solution.status() != PointSolver.Status.OK || solution.images().size() != DATA.size())
            return Optional.empty();
        var predictions = solution.images().stream()
                .map(p -> new Prediction(toSkyFrame(p.theta()), p.mu(), solution.relative(p))).toList();
        var best = ASSIGNMENTS.stream().min(Comparator.comparingDouble(order -> separation(predictions, order)))
                .orElseThrow();
        var images = best.stream().map(predictions::get).toList();
        var residuals = new ArrayList<Double>();
        for (int i = 0; i < DATA.size(); i++) {
            if ((images.get(i).mu > 0) != (i % 2 == 0)) return Optional.empty();
            Vec2 offset = images.get(i).sky.minus(DATA.get(i).observed);
            residuals.add(offset.x() / .005);
            residuals.add(offset.y() / .005);
        }
        // Propagate independent 20% flux errors into ratios to A, ignoring shared covariance.
        for (int i = 1; i < DATA.size(); i++) {
            double observed = DATA.get(i).flux / DATA.getFirst().flux;
            double predicted = abs(images.get(i).mu / images.getFirst().mu);
            residuals.add((predicted - observed) / (sqrt(2) * .2 * observed));
        }
        return Optional.of(new Evaluation(this, images, List.copyOf(residuals)));
    }
}
