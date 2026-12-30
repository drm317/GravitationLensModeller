package lensing.cli;

import lensing.io.Csv;
import lensing.physics.Fermat;
import lensing.physics.Lens;
import lensing.physics.RayTracing;
import lensing.physics.Vec2;

import java.io.*;
import java.nio.file.*;

import static java.lang.Math.*;
import static lensing.physics.PointSolver.*;

record Simulation(String prefix, RayTracing field, int points, int steps, int fermatGrid,
                  boolean grid, boolean pointOnly, Double distance) {
    void run() throws IOException {
        Solution solution = solve(field.lens(), field.source(), steps);
        catalogue(solution);
        if (!pointOnly) rasters();
        curves();
        if (fermatGrid > 0)
            Csv.surface(prefix + "_fermat.csv", "theta_x,theta_y", fermatGrid, field.width(), Vec2.ZERO,
                        t -> Fermat.at(field.lens(), t, field.source()).total());
        metadata(solution);
        System.out.println("Output prefix: " + prefix);
    }

    private void catalogue(Solution s) throws IOException {
        System.out.printf("Point-source solution: %s, %d discrete image(s)%n", s.label(), s.images().size());
        if (s.status() == Status.EINSTEIN_RING)
            System.out.printf("Continuous Einstein ring: radius %.10g arcsec; no discrete image delays.%n", s.ringRadius());
        if ((s.warnings() & NEAR_CAUSTIC) != 0)
            System.err.println("Warning: near a caustic. Refine and inspect image multiplicity and magnification.");
        if ((s.warnings() & NEAR_SINGULAR) != 0)
            System.err.println("Warning: candidate at the singular centre excluded (pseudocaustic).");
        if (s.status() == Status.UNRESOLVED)
            System.err.println("Warning: unresolved point-image solution. The catalogue may be incomplete.");

        try (var file = new Csv(prefix + "_images.csv",
                "image,theta_x,theta_y,residual_arcsec,detA,mu_signed,mu_abs,parity,type,geometric_arcsec2,"
                + "mass_potential_arcsec2,shear_potential_arcsec2,fermat_arcsec2,relative_fermat_arcsec2,delay_days,in_field")) {
            int id = 0;
            for (Image image : s.images()) {
                Vec2 t = image.theta();
                Fermat f = image.fermat();
                double delta = s.relative(image);
                boolean inside = max(abs(t.x()), abs(t.y())) <= field.width() / 2;
                String days = distance == null ? "" : Double.toString(Fermat.delayDays(delta, distance));
                file.row(++id, t.x(), t.y(), image.residual(), image.evaluation().det(), image.mu(),
                        abs(image.mu()), image.parity(), image.label(), f.geometric(), f.mass(), f.shear(),
                        f.total(), delta, days, inside ? 1 : 0);
                System.out.printf("  %d: (% .8f, % .8f) arcsec  mu=% .8g  %-8s  delta_phi=%.8g arcsec^2%s%s%n",
                        id, t.x(), t.y(), image.mu(), image.label(), delta,
                        days.isEmpty() ? "" : "  delay=" + days + " d", inside ? "" : "  [outside image field]");
            }
        }
        if (s.status() == Status.OK)
            System.out.printf("Point-source total unsigned magnification: %.10g%n",
                    s.images().stream().mapToDouble(p -> abs(p.mu())).sum());
    }

    private void curves() throws IOException {
        Lens lens = field.lens();
        try (var critical = new Csv(prefix + "_critical.csv", "phi_rad,theta_x,theta_y,beta_x,beta_y,detA");
             var pseudo = new Csv(prefix + "_pseudocaustic.csv", "phi_rad,beta_x,beta_y")) {
            if (lens.b() == 0) {
                System.out.println("No mass critical curve or caustic (CSV headers only).");
                return;
            }
            double maxDet = 0;
            for (int i = 0; i <= points; i++) {
                double phi = TAU * i / points;
                Vec2 t = lens.critical(phi), p = lens.pseudocaustic(phi);
                var e = lens.evaluate(t);
                maxDet = max(maxDet, abs(e.det()));
                critical.row(phi, t.x(), t.y(), e.beta().x(), e.beta().y(), e.det());
                pseudo.row(phi, p.x(), p.y());
            }
            System.out.printf("Critical curve: %d segments, max |det A| at samples = %.3g%n", points, maxDet);
        }
    }

    private DataOutputStream raster(String suffix) throws IOException {
        return new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(Path.of(prefix + suffix))));
    }

    private void rasters() throws IOException {
        int n = field.pixels();
        double flux = 0, edge = 0;
        try (var image = raster(".pgm"); var parity = raster("_parity.ppm");
             var diagnostics = grid ? new Csv(prefix + "_grid.csv",
                     "theta_x,theta_y,beta_x,beta_y,A11,A12,A21,A22,detA,mu_signed,kappa,shear1,shear2,parity") : null) {
            image.writeBytes("P5\n" + n + " " + n + "\n65535\n");
            parity.writeBytes("P6\n" + n + " " + n + "\n255\n");
            for (int j = 0; j < n; j++) {
                for (int i = 0; i < n; i++) {
                    double brightness = field.pixel(i, j);
                    flux += brightness;
                    if (i == 0 || i == n - 1 || j == 0 || j == n - 1) edge = max(edge, brightness);
                    image.writeShort((int) round(65535 * brightness));
                    int sign = diagnostic(field.position(i + .5, j + .5), diagnostics);
                    int rgb = switch (sign) {
                        case 1 -> 0x369bc5;
                        case -1 -> 0xe6813c;
                        default -> 0x23272e;
                    };
                    parity.writeByte(rgb >> 16);
                    parity.writeShort(rgb);
                }
            }
        }
        // Divide integrated image flux by the unlensed Gaussian integral 2πσ².
        double ratio = field.width() / n / field.sigma();
        System.out.printf("Captured extended-source flux magnification: %.10g%n", flux * ratio * ratio / TAU);
        System.out.printf("Maximum edge brightness (source peak = 1): %.6g%n", edge);
        if (edge > 1e-3) System.err.println("Warning: image may extend outside the field of view.");
    }

    private int diagnostic(Vec2 t, Csv file) throws IOException {
        if (field.lens().singularAt(t)) {
            if (file != null) file.row(t.x(), t.y(), "nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,nan,undefined");
            return 0;
        }
        var e = field.lens().evaluate(t);
        if (file != null) file.row(t.x(), t.y(), e.beta().x(), e.beta().y(), e.a11(), e.a12(), e.a12(),
                e.a22(), e.det(), e.mu(), e.kappa(), e.shear1(), e.shear2(), e.parity());
        return e.parity();
    }

    private void metadata(Solution s) throws IOException {
        Lens l = field.lens();
        Files.writeString(Path.of(prefix + "_config.json"), """
                {
                  "source_x": %s, "source_y": %s, "sigma": %s,
                  "b": %s, "q": %s, "gamma1": %s, "gamma2": %s,
                  "field_width": %s, "pixels": %s, "samples": %s,
                  "curve_points": %s, "grid": %s,
                  "point_only": %s, "solver_steps": %s, "fermat_grid": %s,
                  "solver_status": "%s", "solver_warnings": %s, "point_image_count": %s,
                  "ring_radius": %s, "time_delay_distance_mpc": %s
                }
                """.formatted(field.source().x(), field.source().y(), field.sigma(), l.b(), l.q(),
                        l.gamma1(), l.gamma2(), field.width(), field.pixels(), field.samples(), points,
                        grid, pointOnly, steps, fermatGrid, s.label(), s.warnings(), s.images().size(),
                        s.ringRadius(), distance));
    }
}
