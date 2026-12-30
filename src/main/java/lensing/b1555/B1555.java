package lensing.b1555;

import lensing.io.Csv;
import lensing.physics.Fermat;
import lensing.physics.Lens;
import lensing.physics.Vec2;

import java.io.IOException;
import java.util.Locale;

import static lensing.b1555.B1555Model.*;
import static lensing.b1555.Cosmology.*;

public record B1555(String prefix) {
    public static void main(String[] args) {
        Locale.setDefault(Locale.ROOT);
        try {
            if (args.length > 1) throw new IllegalArgumentException("Usage: b1555 [output-prefix]");
            new B1555(args.length == 0 ? "b1555" : args[0]).run();
        } catch (IOException | ArithmeticException | IllegalArgumentException e) {
            System.err.println(e.getMessage());
            System.exit(1);
        }
    }

    private void run() throws IOException {
        var published = table4().evaluate().orElseThrow(() -> new ArithmeticException("Invalid Table 4 model"));
        var fit = B1555Fit.fit(published);
        System.out.printf("EdS cosmology: H0=100 h, Ddt=%.8f h^-1 Mpc (z_l=.5,z_s=1.5), alternate %.8f (1,3)%n",
                          HISTORICAL.timeDelayDistance(), ALTERNATIVE.timeDelayDistance());
        try (var file = new Csv(prefix + "_parameters.csv",
                "model,b_arcsec,axis_ratio,pa_deg,lens_east_arcsec,lens_north_arcsec,source_east_arcsec,"
                + "source_north_arcsec,sigma_kms_z05_15,sigma_kms_z1_3,chi2_position,chi2_flux,chi2_dof,"
                + "iterations")) {
            report(file, "table4", published, 0);
            report(file, "refit", fit.result(), fit.iterations());
        }
        System.out.println("Refit iterations: " + fit.iterations());
        catalogue(published, fit.result());
        var model = fit.result().model();
        Lens lens = model.lens();
        Vec2 source = model.toLensFrame(model.source());
        Csv.surface(prefix + "_refit_fermat.csv", "east_arcsec,north_arcsec", 240, .9, model.centre(),
                    t -> Fermat.at(lens, model.toLensFrame(t), source).total());
    }

    private void report(Csv file, String tag, Evaluation e, int iterations) throws IOException {
        B1555Model m = e.model();
        double sigma = HISTORICAL.dispersion(m.b());
        // Eleven measurements minus seven fitted parameters leave four degrees of freedom.
        double reduced = e.cost() / 4;
        file.row(tag, m.b(), m.q(), m.pa(), m.centre().x(), m.centre().y(), m.source().x(), m.source().y(),
                 sigma, ALTERNATIVE.dispersion(m.b()), e.positionChi(), e.fluxChi(), reduced, iterations);
        System.out.println(iterations == 0 ? "\nDirect forward calculation from Table 4"
                                           : "\nIndependent local image-plane fit to Table 2");
        System.out.printf("b=%.9f arcsec q=%.7f PA=%.6f deg sigma=%.6f km/s%n", m.b(), m.q(), m.pa(), sigma);
        System.out.printf("Lens (E,N)=(%.7f, %.7f)  source=(%.7f, %.7f) arcsec%n",
                m.centre().x(), m.centre().y(), m.source().x(), m.source().y());
        System.out.printf("chi2_pos=%.5f chi2_flux=%.5f chi2/dof=%.6f%n", e.positionChi(), e.fluxChi(), reduced);
        for (int i = 0; i < DATA.size(); i++) {
            var p = e.images().get(i);
            System.out.printf("%c  (% .7f, % .7f)  mu=% .5f  delay=%.5f h^-1 d  ratio=%.5f%n",
                    'A' + i, p.sky().x(), p.sky().y(), p.mu(), p.delay(HISTORICAL), e.ratio(i));
        }
        curves(tag, m);
    }

    private void catalogue(Evaluation published, Evaluation fit) throws IOException {
        try (var file = new Csv(prefix + "_images.csv",
                "image,observed_east_arcsec,observed_north_arcsec,observed_flux_mjy,paper_east_arcsec,"
                + "paper_north_arcsec,paper_mu,paper_delay_h_inv_days,table4_east_arcsec,table4_north_arcsec,"
                + "table4_mu,table4_delay_h_inv_days,table4_residual_mas,refit_east_arcsec,refit_north_arcsec,"
                + "refit_mu,refit_delay_h_inv_days,refit_residual_mas,observed_ratio,paper_ratio,table4_ratio,"
                + "refit_ratio,table4_delay_alt_h_inv_days,refit_delay_alt_h_inv_days")) {
            for (int i = 0; i < DATA.size(); i++) {
                Datum d = DATA.get(i);
                Prediction a = published.images().get(i), b = fit.images().get(i);
                file.row((char) ('A' + i), d.observed().x(), d.observed().y(), d.flux(),
                        d.paper().x(), d.paper().y(), d.mu(), d.delay(),
                        a.sky().x(), a.sky().y(), a.mu(), a.delay(HISTORICAL), 1000 * a.sky().minus(d.paper()).norm(),
                        b.sky().x(), b.sky().y(), b.mu(), b.delay(HISTORICAL), 1000 * b.sky().minus(d.paper()).norm(),
                        d.flux() / DATA.getFirst().flux(), Math.abs(d.mu() / DATA.getFirst().mu()),
                        published.ratio(i), fit.ratio(i), a.delay(ALTERNATIVE), b.delay(ALTERNATIVE));
            }
        }
    }

    private void curves(String tag, B1555Model m) throws IOException {
        Lens lens = m.lens();
        try (var file = new Csv(prefix + "_" + tag + "_curves.csv",
                "phi_rad,critical_east_arcsec,critical_north_arcsec,caustic_east_arcsec,caustic_north_arcsec,"
                + "pseudo_east_arcsec,pseudo_north_arcsec")) {
            for (int i = 0; i <= 1440; i++) {
                double phi = Math.TAU * i / 1440;
                Vec2 t = lens.critical(phi);
                Vec2 critical = m.toSkyFrame(t), caustic = m.toSkyFrame(lens.map(t));
                Vec2 pseudo = m.toSkyFrame(lens.pseudocaustic(phi));
                file.row(phi, critical.x(), critical.y(), caustic.x(), caustic.y(), pseudo.x(), pseudo.y());
            }
        }
    }
}
