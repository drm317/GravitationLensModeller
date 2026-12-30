package lensing.cli;

import lensing.b1555.B1555;
import lensing.plot.Plot;
import lensing.plot.PlotData;

import java.io.IOException;
import java.net.URISyntaxException;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.lang.Math.*;

/** Exercise the Java entry points, including error exits, in an isolated output directory. */
public final class RegressionTest {
    @TempDir
    Path directory;

    private static void check(boolean condition, String description) {
        if (!condition) throw new AssertionError(description);
    }

    private static String run(boolean success, String... args) throws IOException, InterruptedException {
        var command = new ArrayList<>(List.of(
                Path.of(System.getProperty("java.home"), "bin", "java").toString(),
                "-Djava.awt.headless=true", "-cp", System.getProperty("java.class.path")));
        command.addAll(List.of(args));
        var process = new ProcessBuilder(command).redirectErrorStream(true).start();
        String output = new String(process.getInputStream().readAllBytes());
        check((process.waitFor() == 0) == success, Arrays.toString(args) + "\n" + output);
        return output;
    }

    private String lens(String name, String options, boolean success) throws Exception {
        var args = new ArrayList<>(List.of(Main.class.getName(), "--prefix", directory.resolve(name).toString()));
        args.addAll(List.of(options.split(" +")));
        return run(success, args.toArray(String[]::new));
    }

    private PlotData data(String name) {
        return new PlotData(directory.resolve(name).toString());
    }

    private static double flux(String log) {
        String prefix = "Captured extended-source flux magnification: ";
        return log.lines().filter(s -> s.startsWith(prefix))
                .mapToDouble(s -> Double.parseDouble(s.substring(prefix.length()))).findFirst().orElseThrow();
    }

    @Test
    void simulator() throws Exception {
        double empty = flux(lens("empty", "0 0 .05 0 1 0 0 4 --pixels 400", true));
        check(abs(empty - 1) <= .00001, "empty field flux");
        check(data("empty").rows("_critical").isEmpty(), "empty critical curve");
        double ring = flux(lens("aligned", "0 0 .05 1 1 0 0 4 --pixels 400", true));
        check(abs(ring - 50.1326) <= .0002, "ring flux");
        lens("sie", "--pixels 33 --curve-points 32 --grid", true);
        check(data("sie").rows("_critical").size() == 33, "curve sampling");
        var grid = data("sie").rows("_grid");
        check(grid.size() == 1089 && grid.get(544).text("parity").equals("undefined"), "central singularity");

        lens("pair", ".2 0 .05 1 1 0 0 4 --point-only --fermat-grid 17 --time-delay-distance 1000", true);
        check(Files.notExists(directory.resolve("pair.pgm")), "point-only raster");
        check(data("pair").rows("_fermat").size() == 289, "potential grid");
        check(data("pair").config().text("solver_status").equals("ok"), "double status");
        var images = data("pair").rows("_images");
        check(images.size() == 2, "double multiplicity");
        var a = images.getFirst();
        var b = images.getLast();
        check(a.number("image") == 1 && a.number("parity") == 1 && a.text("type").equals("minimum")
                && a.number("delay_days") == 0, "first arrival");
        check(b.number("image") == 2 && b.number("parity") == -1 && b.text("type").equals("saddle")
                && abs(b.number("delay_days") - 11.20020) <= .00001, "second arrival");
        lens("circle", "0 0 .05 1 1 0 0 4 --point-only", true);
        check(data("circle").rows("_images").isEmpty()
                && data("circle").config().text("solver_status").equals("einstein_ring"), "continuous ring");
        lens("angular", "--point-only", true);
        check(data("angular").config().text("time_delay_distance_mpc").equals("null")
                && data("angular").rows("_images").stream().allMatch(r -> r.text("delay_days").isEmpty()),
                "unspecified distance");
        for (String options : List.of("0 0 .05 1 0", "--pixels 0", "0 0 .05 1 1 .8 .8",
                "--time-delay-distance 0", "--solver-steps 63", "--point-only --grid", "NaN", "--prefix"))
            lens("invalid", options, false);
    }

    @Test
    void discovery() throws Exception {
        run(true, B1555.class.getName(), data("b1555").prefix());
        var images = data("b1555").rows("_images");
        check(images.size() == 4, "B1555 image count");
        for (var image : images) {
            check(image.number("table4_residual_mas") <= 1.5, "published position");
            check(abs(image.number("table4_mu") / image.number("paper_mu") - 1) <= .03, "signed magnification");
            check(abs(image.number("table4_delay_h_inv_days") - image.number("paper_delay_h_inv_days")) <= .003,
                  "published delay");
        }
        var models = data("b1555").rows("_parameters");
        check(abs(models.getFirst().number("chi2_dof") - 2.625) <= .025, "forward objective");
        check(abs(models.getLast().number("chi2_dof") - 2.215) <= .015, "refit objective");
        compareArchive("b1555", "b1555", 1e-7);
        plot("b1555", "b1555");
    }

    @Test
    void examples() throws Exception {
        run(true, Examples.class.getName(), directory.toString());
        for (String name : List.of("quad", "ring", "shear", "double"))
            compareArchive("strong-lens-v3", name, 1e-12);
        plot("lens", "quad");
        plot("arrival", "quad");
    }

    private void plot(String mode, String name) throws Exception {
        Path png = directory.resolve(mode + ".png");
        run(true, Plot.class.getName(), mode, data(name).prefix(), "--output", png.toString());
        var image = ImageIO.read(png.toFile());
        check(image != null && image.getWidth() > 0 && image.getHeight() > 0, mode + " plot");
    }

    private void compareArchive(String folder, String name, double tolerance) throws IOException, URISyntaxException {
        var resource = RegressionTest.class.getResource("/reference/" + folder + "/");
        if (resource == null) throw new AssertionError("Missing reference data for " + folder);
        Path archive = Path.of(resource.toURI());
        try (var entries = Files.newDirectoryStream(archive, name + "*")) {
            for (Path expected : entries) {
                String file = expected.getFileName().toString();
                Path actual = directory.resolve(file);
                if (file.endsWith(".csv")) compareTable(expected, actual, tolerance);
                if (file.endsWith(".pgm") || file.endsWith(".ppm"))
                    check(Files.mismatch(expected, actual) == -1, "raster mismatch " + file);
                if (file.endsWith(".json")) {
                    var original = new PlotData(archive.resolve(name).toString()).config().values();
                    var current = data(name).config().values();
                    check(original.keySet().equals(current.keySet()), "metadata keys");
                    original.forEach((key, value) -> check(equal(value, current.get(key), 0), key));
                }
            }
        }
    }

    private static boolean equal(String a, String b, double tolerance) {
        if (a.equals(b)) return true;
        try {
            return abs(Double.parseDouble(a) - Double.parseDouble(b)) <= tolerance;
        } catch (NumberFormatException ignored) {
            return false;
        }
    }

    private static void compareTable(Path expected, Path actual, double tolerance) throws IOException {
        try (var original = Files.newBufferedReader(expected); var generated = Files.newBufferedReader(actual)) {
            String line;
            int row = 0;
            while ((line = original.readLine()) != null) {
                row++;
                String next = generated.readLine();
                if (next == null) throw new AssertionError("Missing row " + row + " in " + actual);
                String[] a = line.split(",", -1), b = next.split(",", -1);
                if (a.length != b.length) throw new AssertionError("Column count in " + actual);
                for (int i = 0; i < a.length; i++)
                    if (!equal(a[i], b[i], tolerance))
                        throw new AssertionError(actual + " row " + row + " column " + (i + 1) + ": " + a[i] + " vs " + b[i]);
            }
            check(generated.readLine() == null, "extra rows in " + actual);
        }
    }
}
