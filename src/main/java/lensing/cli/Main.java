package lensing.cli;

import lensing.physics.Lens;
import lensing.physics.RayTracing;
import lensing.physics.Vec2;

import java.io.IOException;
import java.util.Locale;

public final class Main {
    private static final String USAGE = """
            Usage: lens [source_x source_y sigma b q gamma1 gamma2 field_width]
                        [--pixels N] [--samples N] [--curve-points N]
                        [--prefix PATH] [--grid] [--point-only]
                        [--solver-steps N] [--time-delay-distance MPC] [--fermat-grid N]
            Defaults: 0.04 0.03 0.045 1 0.7 0 0 4
                      --pixels 800 --samples 2 --curve-points 1440 --prefix lens --solver-steps 4096
            Angles in arcsec. Require sigma > 0, b >= 0, .01 <= q <= 1 and |gamma| < 1.
            --samples N uses N × N subpixels. --grid writes pixel-centre diagnostics.
            --point-only skips rasters. --fermat-grid N samples the arrival surface on an N × N grid.
            Supply DΔt = (1+z_l) D_l D_s/D_ls in Mpc for delays in days.
            The output directory must already exist.
            """;

    public static void main(String[] args) {
        Locale.setDefault(Locale.ROOT);
        if (args.length == 1 && args[0].equals("--help")) {
            System.out.print(USAGE);
            return;
        }
        try {
            parse(args).run();
        } catch (IllegalArgumentException | ArithmeticException | IOException e) {
            System.err.println(e.getMessage());
            if (e instanceof IllegalArgumentException) System.err.print(USAGE);
            System.exit(1);
        }
    }

    private static int integer(String value, int min, int max) {
        int n = Integer.parseInt(value);
        if (n < min || n > max) throw new IllegalArgumentException("Out of range: " + value);
        return n;
    }

    private static Simulation parse(String[] args) {
        double[] p = {.04, .03, .045, 1, .7, 0, 0, 4};
        int count = 0, pixels = 800, samples = 2, points = 1440, steps = 4096, fermatGrid = 0;
        boolean grid = false, pointOnly = false;
        String prefix = "lens";
        Double distance = null;
        for (int i = 0; i < args.length; i++) {
            String option = args[i];
            if (option.equals("--grid")) grid = true;
            else if (option.equals("--point-only")) pointOnly = true;
            else if (!option.startsWith("--")) {
                if (count == p.length) throw new IllegalArgumentException("Too many parameters");
                p[count++] = Double.parseDouble(option);
            } else {
                if (++i == args.length) throw new IllegalArgumentException("Missing value for " + option);
                String value = args[i];
                switch (option) {
                    case "--pixels" -> pixels = integer(value, 16, 4096);
                    case "--samples" -> samples = integer(value, 1, 16);
                    case "--curve-points" -> points = integer(value, 16, 100_000);
                    case "--solver-steps" -> steps = integer(value, 64, 1_000_000);
                    case "--fermat-grid" -> fermatGrid = integer(value, 16, 2048);
                    case "--prefix" -> prefix = value;
                    case "--time-delay-distance" -> distance = Double.valueOf(value);
                    default -> throw new IllegalArgumentException("Unknown option " + option);
                }
            }
        }
        if (distance != null && (!Double.isFinite(distance) || distance <= 0))
            throw new IllegalArgumentException("Expected a positive time-delay distance");
        if (prefix.isEmpty() || prefix.length() > 4000) throw new IllegalArgumentException("Invalid prefix");
        if (pointOnly && grid) throw new IllegalArgumentException("--grid requires raster rendering");
        Lens lens = new Lens(p[3], p[4], p[5], p[6]);
        var field = new RayTracing(lens, new Vec2(p[0], p[1]), p[2], p[7], pixels, samples);
        return new Simulation(prefix, field, points, steps, fermatGrid, grid, pointOnly, distance);
    }
}
