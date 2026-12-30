package lensing.b1555;

import static java.lang.Math.*;

/** Historical Einstein–de Sitter model with H₀ = 100 h km/s/Mpc. */
record Cosmology(double lensRedshift, double sourceRedshift) {
    static final Cosmology HISTORICAL = new Cosmology(.5, 1.5);
    static final Cosmology ALTERNATIVE = new Cosmology(1, 3);
    private static final double C_KMS = 299792.458;

    // Analytic comoving distance in h⁻¹ Mpc.
    private static double chi(double z) { return 2 * C_KMS / 100 * (1 - 1 / sqrt(1 + z)); }

    double timeDelayDistance() {
        double l = chi(lensRedshift), s = chi(sourceRedshift);
        return l * s / (s - l);
    }

    // Isothermal normalisation b = 4π (σ/c)² D_ls/D_s, converted to arcseconds.
    private double angularFactor() {
        return toDegrees(4 * PI * (1 - chi(lensRedshift) / chi(sourceRedshift))) * 3600;
    }

    double angularB(double sigma) { return angularFactor() * pow(sigma / C_KMS, 2); }
    double dispersion(double b) { return C_KMS * sqrt(b / angularFactor()); }
}
