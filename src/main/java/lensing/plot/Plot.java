package lensing.plot;

import lensing.physics.Vec2;

import java.awt.Color;
import java.io.IOException;
import java.util.List;
import java.util.Locale;
import java.util.function.Function;

import lensing.plot.PlotData.Row;
import static java.lang.Math.*;
import static lensing.plot.Figure.*;

public final class Plot {
    public static void main(String[] args) {
        Locale.setDefault(Locale.ROOT);
        String usage = "Usage: plot lens|arrival|b1555 PREFIX [--output FILE.png]";
        try {
            if (args.length != 2 && !(args.length == 4 && args[2].equals("--output")))
                throw new IllegalArgumentException(usage);
            var data = new PlotData(args[1]);
            String title = switch (args[0]) {
                case "lens" -> "Strong gravitational lensing   /   SIE and external shear";
                case "arrival" -> "Point images and gravitational time delays";
                case "b1555" -> "CLASS B1555+375   /   Discovery model reconstruction";
                default -> throw new IllegalArgumentException(usage);
            };
            try (var figure = new Figure(title)) {
                String suffix = switch (args[0]) {
                    case "lens" -> analysis(figure, data);
                    case "arrival" -> arrival(figure, data);
                    default -> comparison(figure, data);
                };
                figure.save(args.length == 4 ? args[3] : args[1] + suffix);
            }
        } catch (IOException | IllegalArgumentException e) {
            System.err.println(e.getMessage());
            System.exit(1);
        }
    }

    private static double radius(List<Row> rows, Function<Row, Vec2> point, Vec2 centre) {
        return rows.stream().map(point).map(p -> p.minus(centre))
                .mapToDouble(p -> max(abs(p.x()), abs(p.y()))).max().orElse(0);
    }

    private static Figure.Plane brightness(Figure f, PlotData data, Row cfg, List<Row> curve) throws IOException {
        if (cfg.text("point_only").equals("true")) throw new IOException("Run lens without --point-only first");
        f.panel(0, "Lensed surface brightness", "Dark to light   0 – 1 of source peak       Cyan   critical curve");
        var plane = f.new Plane(Vec2.ZERO, cfg.number("field_width") / 2, false, "θx, θy  (arcsec)");
        plane.raster(data.raster(false));
        plane.line(curve, r -> r.pair("theta_x", "theta_y"), CYAN, true);
        return plane;
    }

    private static String analysis(Figure f, PlotData data) throws IOException {
        Row cfg = data.config();
        var curve = data.rows("_critical");
        var pseudo = data.rows("_pseudocaustic");
        brightness(f, data, cfg, curve);
        f.panel(1, "Image parity", "Blue   positive       Orange   negative       Dark   critical or undefined");
        var parity = f.new Plane(Vec2.ZERO, cfg.number("field_width") / 2, false, "θx, θy  (arcsec)");
        parity.raster(data.raster(true));
        parity.line(curve, r -> r.pair("theta_x", "theta_y"), INK, false);
        Vec2 source = cfg.pair("source_x", "source_y");
        double sigma = cfg.number("sigma");
        Function<Row, Vec2> beta = r -> r.pair("beta_x", "beta_y");
        double extent = max(.01, max(abs(source.x()), abs(source.y())) + 2.5 * sigma);
        double detail = max(extent, radius(curve, beta, Vec2.ZERO));
        double full = max(detail, radius(pseudo, beta, Vec2.ZERO));
        for (int i = 2; i <= 3; i++) {
            f.panel(i, i == 2 ? "Source plane" : "Caustic detail", i == 2
                    ? "Pink   caustic       Blue   pseudocaustic       Orange   source at 1σ and 2σ"
                    : "b = %.3g″     q = %.3g     γ₁ = %.3g     γ₂ = %.3g".formatted(
                            cfg.number("b"), cfg.number("q"), cfg.number("gamma1"), cfg.number("gamma2")));
            var plane = f.new Plane(Vec2.ZERO, 1.15 * (i == 2 ? full : detail), false, "βx, βy  (arcsec)");
            plane.line(curve, beta, PINK, false);
            plane.line(pseudo, beta, BLUE, true);
            plane.source(source, sigma);
        }
        return "_analysis.png";
    }

    private static Color typeColour(Row image) {
        return switch (image.text("type")) {
            case "minimum" -> new Color(0xf9da70);
            case "saddle" -> new Color(0xfa82b6);
            case "maximum" -> CYAN;
            default -> Color.WHITE;
        };
    }

    private static String arrival(Figure f, PlotData data) throws IOException {
        Row cfg = data.config();
        var images = data.rows("_images");
        var light = brightness(f, data, cfg, data.rows("_critical"));
        var surface = data.surface((int) cfg.number("fermat_grid"), images);
        for (Row p : images) if (p.number("in_field") == 1)
            light.mark(p.pair("theta_x", "theta_y"), typeColour(p), p.text("image"), true, p.text("type"));
        f.panel(1, "Fermat arrival surface", "Relative potential   %.4g to %.4g arcsec²   /   purple to yellow"
                .formatted(surface.low(), surface.high()));
        var plane = f.new Plane(Vec2.ZERO, cfg.number("field_width") / 2, false, "θx, θy  (arcsec)");
        plane.raster(surface.image());
        for (Row p : images) if (p.number("in_field") == 1)
            plane.mark(p.pair("theta_x", "theta_y"), typeColour(p), p.text("image"), true, p.text("type"));

        String distance = cfg.text("time_delay_distance_mpc");
        boolean days = !distance.equals("null");
        String column = days ? "delay_days" : "relative_fermat_arcsec2";
        f.panel(2, "Relative arrival times", days ? "Delay in days     DΔt = " + distance + " Mpc"
                : "Relative Fermat potential in arcsec²     Distance unspecified");
        double maxDelay = images.stream().mapToDouble(p -> p.number(column)).max().orElse(0);
        int spacing = min(105, 490 / max(1, images.size()));
        if (images.isEmpty()) f.text("No discrete image catalogue", 0, 80, 22, INK);
        for (int i = 0; i < images.size(); i++) {
            Row p = images.get(i);
            double value = p.number(column);
            int y = 35 + i * spacing, width = (int) round(410 * value / max(maxDelay, 1e-12));
            f.text(p.text("image"), -45, y + 7, 20, INK);
            f.bar(0, y - spacing / 4, width, spacing / 2, typeColour(p));
            f.text("%.4g".formatted(value), width + 14, y + 7, 20, INK);
        }
        f.panel(3, "Point-image catalogue", "Solver   " + cfg.text("solver_status")
                + (cfg.number("solver_warnings") == 0 ? "" : "     Boundary warning"));
        String[] labels = {"Image", "θx (″)", "θy (″)", "Signed μ", "Type"};
        for (int i = 0; i < labels.length; i++) f.text(labels[i], -48 + 122 * i, 23, 19, BLUE);
        for (int i = 0; i < images.size(); i++) {
            Row p = images.get(i);
            int y = 76 + i * min(60, 380 / images.size());
            f.marker(-40, y - 6, typeColour(p), "", false, p.text("type"));
            f.text(p.text("image"), -20, y, 19, INK);
            String[] keys = {"theta_x", "theta_y", "mu_signed"};
            for (int j = 0; j < keys.length; j++)
                f.text("%+.4g".formatted(p.number(keys[j])), 74 + 122 * j, y, 19, INK);
            f.text(p.text("type"), 440, y, 19, INK);
        }
        f.text("b = %.3g″     q = %.3g     γ₁ = %.3g     γ₂ = %.3g".formatted(
                cfg.number("b"), cfg.number("q"), cfg.number("gamma1"), cfg.number("gamma2")), -45, 510, 20, INK);
        return "_arrival.png";
    }

    private static String comparison(Figure f, PlotData data) throws IOException {
        var images = data.rows("_images");
        var curve = data.rows("_table4_curves");
        var model = data.rows("_parameters").getFirst();
        Vec2 centre = model.sky("lens"), source = model.sky("source");
        for (int i = 0; i <= 1; i++) {
            boolean full = i == 0;
            f.panel(i, full ? "Table 4 forward model" : "Tangential caustic",
                    full ? "Blue   critical curve      Dashed   pseudocaustic      Orange   prediction"
                         : "Pink   caustic and source      Cross   lens centre");
            double extent = radius(curve, r -> r.sky("caustic"), centre);
            if (full) extent = max(extent, max(radius(curve, r -> r.sky("critical"), centre),
                                               radius(curve, r -> r.sky("pseudo"), centre)));
            var plane = f.new Plane(centre, extent * 1.13, true, "East ←   North ↑   (mas)");
            plane.line(curve, r -> r.sky("caustic"), PINK, false);
            plane.mark(centre, INK, "", false, "cross");
            plane.mark(source, PINK, full ? "" : "Source", false, "minimum");
            if (full) {
                plane.line(curve, r -> r.sky("critical"), BLUE, false);
                plane.line(curve, r -> r.sky("pseudo"), GREY, true);
                for (Row row : images) {
                    plane.mark(row.sky("observed"), INK, row.text("image"), false, "cross");
                    plane.mark(row.sky("table4"), ORANGE, "", false, "outline");
                }
            }
        }
        groupedBars(f, images.subList(1, 4), true);
        groupedBars(f, images, false);
        return "_comparison.png";
    }

    private static void groupedBars(Figure f, List<Row> rows, boolean ratios) {
        f.panel(ratios ? 2 : 3, ratios ? "Unsigned flux ratios" : "Delay from C  (h⁻¹ days)",
                (ratios ? "Grey   MERLIN ± 1σ       " : "") + "Blue   Marlow et al. (1999)       Orange   Table 4 model");
        String[] keys = ratios ? new String[]{"observed_ratio", "paper_ratio", "table4_ratio"}
                               : new String[]{"paper_delay_h_inv_days", "table4_delay_h_inv_days"};
        Color[] colours = ratios ? new Color[]{GREY, BLUE, ORANGE} : new Color[]{BLUE, ORANGE};
        double limit = ratios ? 1.2 : 3.2;
        for (int i = 0; i <= 4; i++) {
            int y = 500 - i * 120;
            f.bar(0, y, SIZE, 1, Color.LIGHT_GRAY);
            f.text("%.1f".formatted(i * limit / 4), -50, y + 5, 18, INK);
        }
        for (int i = 0; i < rows.size(); i++) {
            Row row = rows.get(i);
            int x = (int) ((i + .5) * SIZE / rows.size());
            f.text(row.text("image") + (ratios ? "/A" : ""), x - 12, 532, 20, INK);
            for (int j = 0; j < keys.length; j++) {
                int h = (int) round(480 * row.number(keys[j]) / limit);
                int left = x + 36 * j - keys.length * 18;
                f.bar(left, 500 - h, 33, h, colours[j]);
                if (ratios && j == 0) {
                    int error = (int) round(h * .2 * sqrt(2));
                    f.bar(left + 16, 500 - h - error, 2, error * 2, INK);
                    for (int sign : new int[]{-1, 1}) f.bar(left + 7, 500 - h + sign * error, 20, 2, INK);
                }
            }
        }
    }
}
