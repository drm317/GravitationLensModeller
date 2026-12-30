package lensing.b1555;

import lensing.physics.Vec2;

import java.util.List;
import lensing.b1555.B1555Model.Evaluation;

import static java.lang.Math.*;

record B1555Fit(Evaluation result, int iterations) {
    private static final int PARAMETERS = 7;

    // Condition the Jacobian by measuring angles in 10 degrees and offsets in 0.1 arcsec.
    private static double[] pack(B1555Model m) {
        return new double[]{m.b() / .1, m.q(), m.pa() / 10, m.centre().x() / .1, m.centre().y() / .1,
                            m.source().x() / .1, m.source().y() / .1};
    }

    private static B1555Model unpack(double[] x) {
        return new B1555Model(.1 * x[0], x[1], 10 * x[2], new Vec2(.1 * x[3], .1 * x[4]),
                              new Vec2(.1 * x[5], .1 * x[6]));
    }

    private static List<Double> shifted(double[] x, int parameter, double delta) {
        double[] trial = x.clone();
        trial[parameter] += delta;
        return unpack(trial).evaluate().orElseThrow(() ->
                new ArithmeticException("Finite difference left the four-image region")).residuals();
    }

    private static double[][] normalEquations(double[] x, List<Double> residuals) {
        // Central finite differences of all eleven normalised observables.
        int n = x.length;
        double[][] jacobian = new double[residuals.size()][n];
        for (int j = 0; j < n; j++) {
            double h = 1e-5 * max(1, abs(x[j]));
            var plus = shifted(x, j, h);
            var minus = shifted(x, j, -h);
            for (int k = 0; k < residuals.size(); k++)
                jacobian[k][j] = (plus.get(k) - minus.get(k)) / (2 * h);
        }
        // Assemble the augmented system [JᵀJ | −Jᵀr].
        double[][] a = new double[n][n + 1];
        for (int k = 0; k < residuals.size(); k++) {
            double[] row = jacobian[k];
            for (int i = 0; i < n; i++) {
                a[i][n] -= row[i] * residuals.get(k);
                for (int j = 0; j < n; j++) a[i][j] += row[i] * row[j];
            }
        }
        return a;
    }

    private static void eliminate(double[][] a) {
        // Gauss–Jordan elimination with partial pivoting leaves the update in the last column.
        int n = a.length;
        for (int i = 0; i < n; i++) {
            int pivot = i;
            for (int j = i + 1; j < n; j++)
                if (abs(a[j][i]) > abs(a[pivot][i])) pivot = j;
            double scale = a[pivot][i];
            if (abs(scale) < 1e-20) throw new ArithmeticException("Singular normal equations");
            double[] swap = a[i];
            a[i] = a[pivot];
            a[pivot] = swap;
            for (int k = i; k <= n; k++) a[i][k] /= scale;
            for (int j = 0; j < n; j++) {
                if (j == i) continue;
                double factor = a[j][i];
                for (int k = i; k <= n; k++) a[j][k] -= factor * a[i][k];
            }
        }
    }

    static B1555Fit fit(Evaluation seed) {
        Evaluation current = seed;
        double[] x = pack(seed.model());
        double lambda = 1e-3;
        for (int iteration = 1; iteration <= 150; iteration++) {
            double[][] a = normalEquations(x, current.residuals());
            double gradientSquared = 0;
            for (int i = 0; i < PARAMETERS; i++) {
                gradientSquared += a[i][PARAMETERS] * a[i][PARAMETERS];
                // Levenberg–Marquardt damping limits steps in weakly constrained directions.
                a[i][i] += lambda * max(a[i][i], 1);
            }
            if (gradientSquared < 1e-12) return new B1555Fit(current, iteration);
            eliminate(a);
            double[] trial = x.clone();
            for (int i = 0; i < PARAMETERS; i++) trial[i] += a[i][PARAMETERS];
            var next = unpack(trial).evaluate();
            if (next.isPresent() && next.get().cost() < current.cost()) {
                double change = current.cost() - next.get().cost();
                current = next.get();
                x = trial;
                lambda = max(1e-10, lambda * .25);
                if (change < 1e-12 * (1 + current.cost())) return new B1555Fit(current, iteration);
            } else {
                lambda *= 10;
                if (lambda > 1e13) break;
            }
        }
        throw new ArithmeticException("B1555 fit did not converge");
    }
}
